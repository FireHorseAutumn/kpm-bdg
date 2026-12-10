#pragma once

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numbers>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bdg {

/// CSR sparse matrix, FP64. Same layout as kpm-tightbinding's
/// kpm::CsrMatrix; kept as the local CSR surface per the DESIGN.md
/// section 6 decision recorded there.
struct CsrMatrix {
  int n = 0;                  // matrix dimension
  std::vector<int> row_ptr;   // size n + 1
  std::vector<int> col_idx;   // size nnz
  std::vector<double> values; // size nnz

  int nnz() const { return static_cast<int>(values.size()); }
};

// s± is deferred: one-band lattice, multi-pocket concept (DESIGN.md §1).
enum class Pairing { SWave, DWave };
enum class Boundary { Open, Periodic };

/// Mean-field BdG on the LxL square lattice: hopping t, chemical
/// potential mu, imposed pairing delta. Nambu doubling makes the
/// Hamiltonian 2L^2 x 2L^2 with a particle-hole-symmetric spectrum.
/// mu_offset optionally adds one static on-site chemical-potential offset
/// per site; empty means the uniform-mu R1-R4 Hamiltonian, otherwise its
/// size must be L^2. Site i has mu_i = mu + mu_offset[i].
struct BdgParams {
  int L = 8;
  double t = 1.0;
  double mu = 0.0;
  double delta = 0.1;
  Pairing pairing = Pairing::SWave;
  Boundary boundary = Boundary::Open;
  std::vector<double> mu_offset;
};

/// Stochastic KPM parameters. a = 0 means unset: the caller must supply
/// a bound on spec(H_BdG) — sqrt((4t + |mu|)^2 + (2*delta)^2) covers clean
/// s-wave; with site offsets, add max|mu_offset| (W/2 for R6 box disorder)
/// to |mu|. The d-wave Delta_k = 2*delta*(cos kx - cos ky) reaches
/// |Delta_k| = 4*delta, so d-wave needs (4*delta)^2. R1's ED gate pins
/// the value actually used.
struct KpmParams {
  int n_cheb = 1000;
  int n_random = 32;
  double a = 0.0;
  double b = 0.0;
  std::uint64_t seed = 0x9E3779B9ULL;
};

/// R6: independent chemical-potential offsets eta_i uniform on
/// [-width/2, width/2). width is the full box width W, so the variance is
/// W^2/12. No realization is recentered to zero sample mean.
struct DisorderParams {
  double width = 0.0;
  int n_realizations = 1;
  std::uint64_t seed = 0xC2B2AE3D27D4EB4FULL;
};

/// Mean moments and DOS, plus the individual realization moments needed
/// for unbiased sample-variance and convergence estimates.
struct DisorderAverage {
  std::vector<double> moments;
  std::vector<std::vector<double>> realization_moments;
  std::vector<std::pair<double, double>> dos;
};

/// R6: one reproducible box-disorder realization. Each draw maps the high
/// 53 bits of mt19937_64 to [0,1) explicitly, then to the box. width = 0
/// returns exact zeros without drawing from the engine.
inline std::vector<double> box_mu_offsets(int L, double width,
                                          std::uint64_t seed) {
  if (L < 2)
    throw std::invalid_argument("box_mu_offsets: L must be >= 2");
  if (!std::isfinite(width) || width < 0.0)
    throw std::invalid_argument("box_mu_offsets: width must be finite and >= 0");
  std::vector<double> eta(static_cast<std::size_t>(L) * L, 0.0);
  if (width == 0.0)
    return eta;
  std::mt19937_64 rng(seed);
  constexpr double inv_two53 = 1.0 / 9007199254740992.0;
  for (double& e : eta) {
    const double u = static_cast<double>(rng() >> 11) * inv_two53;
    e = width * (u - 0.5);
  }
  return eta;
}

/// R1: build the Nambu-doubled BdG Hamiltonian as CSR. Basis: particle
/// indices 0..N-1 then hole indices N..2N-1, sites row-major
/// (i,j) -> i*L + j as in kpm::square_lattice. Hopping matrix element -t,
/// so the periodic dispersion is eps_k = -2t(cos kx + cos ky) - mu.
/// s-wave Delta = delta * I, real. R4 d-wave: Delta_ij = +delta on x
/// bonds, -delta on y bonds, symmetric in i,j — Delta_k =
/// 2 delta (cos kx - cos ky) and E_k = sqrt(xi_k^2 + Delta_k^2).
inline CsrMatrix bdg_square_lattice(const BdgParams& p) {
  if (p.L < 2)
    throw std::invalid_argument("bdg_square_lattice: L must be >= 2");
  const int L = p.L;
  const int N = L * L;
  if (!p.mu_offset.empty() &&
      p.mu_offset.size() != static_cast<std::size_t>(N))
    throw std::invalid_argument("bdg_square_lattice: mu_offset size must be L^2");
  for (double offset : p.mu_offset)
    if (!std::isfinite(offset))
      throw std::invalid_argument("bdg_square_lattice: mu_offset must be finite");
  // Per-row maps keep columns sorted and merge the duplicate edges
  // periodic boundaries create at L = 2.
  std::vector<std::map<int, double>> rows(2 * N);
  auto add = [&](int r, int c, double v) { rows[r][c] += v; };
  const bool dwave = p.pairing == Pairing::DWave;
  for (int i = 0; i < L; ++i) {
    for (int j = 0; j < L; ++j) {
      const int s = i * L + j;
      const double mu_s =
          p.mu_offset.empty() ? p.mu : p.mu + p.mu_offset[s];
      add(s, s, -mu_s);          // h on-site
      add(N + s, N + s, mu_s);   // -h^T on-site
      if (!dwave) {
        add(s, N + s, p.delta);    // Delta block
        add(N + s, s, p.delta);    // Delta† block
      }
      const int in = (i + 1 == L)
                         ? (p.boundary == Boundary::Periodic ? 0 : L)
                         : i + 1;
      const int jn = (j + 1 == L)
                         ? (p.boundary == Boundary::Periodic ? 0 : L)
                         : j + 1;
      if (in < L) {
        const int s2 = in * L + j;
        add(s, s2, -p.t);
        add(s2, s, -p.t);
        add(N + s, N + s2, p.t);  // -h^T hopping
        add(N + s2, N + s, p.t);
        if (dwave) {
          add(s, N + s2, p.delta);   // +delta on x bonds; Delta† = Delta
          add(s2, N + s, p.delta);   // (real symmetric), same four entries
          add(N + s, s2, p.delta);
          add(N + s2, s, p.delta);
        }
      }
      if (jn < L) {
        const int s2 = i * L + jn;
        add(s, s2, -p.t);
        add(s2, s, -p.t);
        add(N + s, N + s2, p.t);
        add(N + s2, N + s, p.t);
        if (dwave) {
          add(s, N + s2, -p.delta);  // -delta on y bonds
          add(s2, N + s, -p.delta);
          add(N + s, s2, -p.delta);
          add(N + s2, s, -p.delta);
        }
      }
    }
  }
  CsrMatrix H;
  H.n = 2 * N;
  H.row_ptr.reserve(2 * N + 1);
  H.row_ptr.push_back(0);
  for (auto& row : rows) {
    for (const auto& [c, v] : row) {
      H.col_idx.push_back(c);
      H.values.push_back(v);
    }
    H.row_ptr.push_back(static_cast<int>(H.col_idx.size()));
  }
  return H;
}

/// R1: dense exact-diagonalization oracle, eigenvalues ascending
/// (Eigen SelfAdjointEigenSolver order). Throws if the eigensolve fails.
inline std::vector<double> exact_eigenvalues(const CsrMatrix& A) {
  Eigen::MatrixXd H = Eigen::MatrixXd::Zero(A.n, A.n);
  for (int row = 0; row < A.n; ++row)
    for (int p = A.row_ptr[row]; p < A.row_ptr[row + 1]; ++p)
      H(row, A.col_idx[p]) += A.values[p];
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(H);
  if (solver.info() != Eigen::Success)
    throw std::runtime_error("exact_eigenvalues: eigensolve failed");
  const auto& ev = solver.eigenvalues();
  return std::vector<double>(ev.data(), ev.data() + ev.size());
}

/// R2: stochastic Chebyshev moments of the rescaled Hamiltonian
/// H' = (H - b*I)/a: mu_n = (1/N)(1/R) sum_r <r|T_n(H')|r> over Rademacher
/// (+/-1) vectors from std::mt19937_64(p.seed), via the vector recurrence
/// t_0 = r, t_1 = H' r, t_{n+1} = 2 H' t_n - t_{n-1}. Returns
/// mu_0..mu_n_cheb (size n_cheb + 1). Deterministic at fixed seed. The
/// caller supplies a bounding spec(H) (see KpmParams).
inline std::vector<double> chebyshev_moments(const CsrMatrix& H,
                                             const KpmParams& p) {
  if (p.n_cheb < 1)
    throw std::invalid_argument("chebyshev_moments: n_cheb must be >= 1");
  if (p.n_random < 1)
    throw std::invalid_argument("chebyshev_moments: n_random must be >= 1");
  if (p.a <= 0.0)
    throw std::invalid_argument(
        "chebyshev_moments: a must bound spec(H) (a = 0 means unset)");
  const int n = H.n;
  auto spmv_scaled = [&](const std::vector<double>& x,
                         std::vector<double>& y) {
    for (int row = 0; row < n; ++row) {
      double acc = 0.0;
      for (int q = H.row_ptr[row]; q < H.row_ptr[row + 1]; ++q)
        acc += H.values[q] * x[H.col_idx[q]];
      y[row] = (acc - p.b * x[row]) / p.a;
    }
  };
  auto dot = [&](const std::vector<double>& u, const std::vector<double>& v) {
    double acc = 0.0;
    for (int i = 0; i < n; ++i)
      acc += u[i] * v[i];
    return acc;
  };
  std::vector<double> mu(p.n_cheb + 1, 0.0);
  std::mt19937_64 rng(p.seed);
  std::vector<double> rvec(n), t_prev(n), t_cur(n), t_next(n);
  for (int r = 0; r < p.n_random; ++r) {
    for (int i = 0; i < n; ++i)
      rvec[i] = (rng() & 1ULL) ? 1.0 : -1.0;
    t_prev = rvec;
    mu[0] += dot(rvec, t_prev);
    spmv_scaled(t_prev, t_cur);
    mu[1] += dot(rvec, t_cur);
    for (int k = 1; k < p.n_cheb; ++k) {
      spmv_scaled(t_cur, t_next);
      for (int i = 0; i < n; ++i)
        t_next[i] = 2.0 * t_next[i] - t_prev[i];
      mu[k + 1] += dot(rvec, t_next);
      std::swap(t_prev, t_cur);
      std::swap(t_cur, t_next);
    }
  }
  const double scale = 1.0 / (static_cast<double>(n) * p.n_random);
  for (double& m : mu)
    m *= scale;
  return mu;
}

/// R3: Jackson damping factors g_0..g_n_cheb (RMP 78, 275 (2006), Eq. 71,
/// the kpm-tightbinding convention). g_0 = 1, g_n -> 0 as n -> n_cheb.
inline std::vector<double> jackson_kernel(int n_cheb) {
  if (n_cheb < 1)
    throw std::invalid_argument("jackson_kernel: n_cheb must be >= 1");
  const double pi = std::numbers::pi;
  std::vector<double> g(n_cheb + 1);
  const double denom = static_cast<double>(n_cheb) + 1.0;
  const double cot = 1.0 / std::tan(pi / denom);
  for (int n = 0; n <= n_cheb; ++n) {
    const double phi = pi * n / denom;
    g[n] = ((n_cheb - n + 1.0) * std::cos(phi) + std::sin(phi) * cot) / denom;
  }
  return g;
}

/// R3: quasiparticle DOS on an energy grid from damped moments: n_grid
/// points uniform in theta = arccos(eps), eps in (-1, 1),
///   rho'(eps) = [g_0 mu_0 + 2 sum_{n=1}^{N-1} g_n mu_n T_n(eps)]
///               / (pi sqrt(1 - eps^2)),
/// unscaled as rho(E) = rho'((E - b)/a) / a with E = a*eps + b. T_n by the
/// recurrence T_{n+1} = 2 eps T_n - T_{n-1} (never cos(n arccos eps)).
/// Returns (E, rho) pairs sorted ascending in E.
inline std::vector<std::pair<double, double>>
kpm_dos(const std::vector<double>& moments, const std::vector<double>& jackson,
        double a, double b, int n_grid) {
  if (moments.size() < 2 || jackson.size() < moments.size())
    throw std::invalid_argument("kpm_dos: moments/jackson size mismatch");
  if (n_grid < 2)
    throw std::invalid_argument("kpm_dos: n_grid must be >= 2");
  const double pi = std::numbers::pi;
  const int n_cheb = static_cast<int>(moments.size()) - 1;
  std::vector<double> w(n_cheb);
  for (int n = 1; n <= n_cheb - 1; ++n)
    w[n] = 2.0 * jackson[n] * moments[n];
  std::vector<std::pair<double, double>> out;
  out.reserve(n_grid);
  for (int k = 0; k < n_grid; ++k) {
    const double theta = pi * (k + 0.5) / n_grid;
    const double eps = std::cos(theta);
    double sum = jackson[0] * moments[0];
    double t_prev = 1.0, t_cur = eps;
    for (int n = 1; n <= n_cheb - 1; ++n) {
      sum += w[n] * t_cur;
      const double t_next = 2.0 * eps * t_cur - t_prev;
      t_prev = t_cur;
      t_cur = t_next;
    }
    const double rho_prime = sum / (pi * std::sin(theta));
    out.emplace_back(a * eps + b, rho_prime / a);
  }
  std::sort(out.begin(), out.end());
  return out;
}

/// R6: average Chebyshev moments and the Jackson DOS over independent
/// box-disorder realizations. Realization q uses disorder seed
/// disorder.seed + q*Cd and KPM-vector seed kpm.seed + q*Ck modulo 2^64;
/// q = 0 therefore retains the existing KPM seed. The input BdgParams must
/// not already contain deterministic offsets. Averaging moments before
/// reconstruction is identical to averaging the linear DOS functional.
inline DisorderAverage disorder_averaged_dos(const BdgParams& p,
                                             const KpmParams& kpm,
                                             const DisorderParams& disorder,
                                             int n_grid) {
  if (!p.mu_offset.empty())
    throw std::invalid_argument(
        "disorder_averaged_dos: input mu_offset must be empty");
  if (!std::isfinite(disorder.width) || disorder.width < 0.0)
    throw std::invalid_argument(
        "disorder_averaged_dos: width must be finite and >= 0");
  if (disorder.n_realizations < 1)
    throw std::invalid_argument(
        "disorder_averaged_dos: n_realizations must be >= 1");
  if (kpm.n_cheb < 1)
    throw std::invalid_argument(
        "disorder_averaged_dos: n_cheb must be >= 1");
  if (n_grid < 2)
    throw std::invalid_argument("disorder_averaged_dos: n_grid must be >= 2");

  constexpr std::uint64_t Cd = 0x9E3779B97F4A7C15ULL;
  constexpr std::uint64_t Ck = 0xD1B54A32D192ED03ULL;
  DisorderAverage out;
  out.moments.assign(static_cast<std::size_t>(kpm.n_cheb) + 1, 0.0);
  out.realization_moments.reserve(disorder.n_realizations);
  for (int r = 0; r < disorder.n_realizations; ++r) {
    const auto q = static_cast<std::uint64_t>(r);
    BdgParams pr = p;
    pr.mu_offset = box_mu_offsets(p.L, disorder.width,
                                  disorder.seed + q * Cd);
    KpmParams kr = kpm;
    kr.seed = kpm.seed + q * Ck;
    auto sample = chebyshev_moments(bdg_square_lattice(pr), kr);
    for (std::size_t n = 0; n < out.moments.size(); ++n)
      out.moments[n] += sample[n];
    out.realization_moments.push_back(std::move(sample));
  }
  const double scale = 1.0 / disorder.n_realizations;
  for (double& m : out.moments)
    m *= scale;
  out.dos = kpm_dos(out.moments, jackson_kernel(kpm.n_cheb), kpm.a, kpm.b,
                    n_grid);
  return out;
}

} // namespace bdg
