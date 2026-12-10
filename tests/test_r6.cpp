// Rung R6 gates, pre-committed in DESIGN.md before execution. The model is
// mu_i = mu + eta_i with iid eta_i uniform on [-W/2, W/2), full box width W,
// fixed imposed s-wave pairing, and no per-realization recentering. Every
// seed, resolution, and statistical bound below is pinned; none is adjusted
// after seeing output. A failed clean, ED, or atomic oracle stops this test
// before the production run.
//
// Seeds: realizations q = 0..31 use disorder seeds D0 + q Cd and KPM seeds
// K0 + q Ck modulo 2^64, with D0 = 0xC2B2AE3D27D4EB4F,
// Cd = 0x9E3779B97F4A7C15, Ck = 0xD1B54A32D192ED03, and the existing
// K0 = 0x9E3779B9. Disorder draws explicitly map the high 53 mt19937_64 bits
// to [0,1). q = 0 retains the clean KPM seed exactly.
//
// R6-D: L = 4 open, W = 0.4, delta = 0.3, q = 0: site-diagonal signs, PHS
// < 1e-12, and delta = 0 ED versus merged +/-spec(h) < 1e-13. At L = 6,
// n_cheb = 64, R = 32, fixed nonzero disorder, moments versus ED have
// linf <= 4 sigma, sigma = 1/sqrt(2*2N*R); this is a small-spectrum gate,
// not the demoted large-spectrum R3 moment-linf check. A two-realization
// L=4 repeat must reproduce every realization moment and the DOS bitwise.
//
// R6-C: W = 0, S = 1 at the verbatim R3 parameters must reproduce every
// energy and DOS value in data/dos_swave_L128.csv exactly.
//
// R6-A: atomic limit t = 0, L = 32, mu = 0, delta = 0.2, W = 0.4,
// n_cheb = 128, R = 4, S = 32. Independent site blocks give eigenvalues
// +/-sqrt(mu_i^2 + delta^2). Direct 256/512-node Gauss-Legendre integration
// over the box supplies exact average moments, independently of CSR/ED/KPM.
// Quadrature linf < 1e-12 and the closed-form second moment to 1e-12.
// With sample standard errors over realizations, n = 1..128 must satisfy
// max|z| <= 6 and mean(z^2) <= 2 against the 512-node reference.
//
// Production: L = 32 periodic, t = 1, mu = 0, delta = 0.2, W = 0.4,
// n_cheb = 2000, R = 4, S = 32, n_grid = 1024, b = 0,
// a = sqrt((4t + |mu| + W/2)^2 + (2 delta)^2). Thus w = pi a/n_cheb is
// 6.63e-3 and w/delta is 0.033, the R3 relative-resolution class. Fixed
// disjoint halves q = 0..15 and q = 16..31 give d/se for each moment
// n = 1..2000 and each DOS grid point, with se = sqrt(s1^2/16 + s2^2/16).
// Both sets require max|d/se| <= 6 and mean((d/se)^2) <= 2. Full standard
// errors, split-half DOS L1, PHS asymmetry, normalization, clean-gap weight,
// and global DOS maxima are diagnostics only. No peak-height, gap-collapse,
// exponent, or thermodynamic-limit claim.

#include "bdg/bdg.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = std::numbers::pi;
constexpr std::uint64_t kDisorderSeed = 0xC2B2AE3D27D4EB4FULL;
int failures = 0;

void check(bool ok, const char* name, const std::string& detail) {
  std::printf("[%s] %s: %s\n", ok ? "pass" : "FAIL", name, detail.c_str());
  if (!ok)
    ++failures;
}

int finish_if_failed() {
  if (failures == 0)
    return 0;
  std::printf("FAILURES (%d); later R6 stages not run\n", failures);
  return 1;
}

bdg::CsrMatrix upper_block(const bdg::CsrMatrix& H, int n) {
  bdg::CsrMatrix h;
  h.n = n;
  h.row_ptr.push_back(0);
  for (int r = 0; r < n; ++r) {
    for (int p = H.row_ptr[r]; p < H.row_ptr[r + 1]; ++p) {
      if (H.col_idx[p] < n) {
        h.col_idx.push_back(H.col_idx[p]);
        h.values.push_back(H.values[p]);
      }
    }
    h.row_ptr.push_back(static_cast<int>(h.col_idx.size()));
  }
  return h;
}

double diagonal(const bdg::CsrMatrix& H, int row) {
  for (int p = H.row_ptr[row]; p < H.row_ptr[row + 1]; ++p)
    if (H.col_idx[p] == row)
      return H.values[p];
  throw std::runtime_error("diagonal: missing entry");
}

std::vector<double> merge_pm(const std::vector<double>& ev) {
  std::vector<double> pm;
  pm.reserve(2 * ev.size());
  for (double e : ev) {
    pm.push_back(e);
    pm.push_back(-e);
  }
  std::sort(pm.begin(), pm.end());
  return pm;
}

double max_abs_diff(const std::vector<double>& a, const std::vector<double>& b,
                    int* argmax = nullptr) {
  if (a.size() != b.size())
    throw std::runtime_error("max_abs_diff: size mismatch");
  double worst = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    const double d = std::abs(a[k] - b[k]);
    if (d > worst) {
      worst = d;
      if (argmax)
        *argmax = static_cast<int>(k);
    }
  }
  return worst;
}

std::vector<double> ed_moments(const std::vector<double>& ev, double a,
                               double b, int n_cheb) {
  std::vector<double> mu(n_cheb + 1, 0.0);
  for (double e : ev) {
    const double x = (e - b) / a;
    double t_prev = 1.0, t_cur = x;
    mu[0] += t_prev;
    mu[1] += t_cur;
    for (int k = 1; k < n_cheb; ++k) {
      const double t_next = 2.0 * x * t_cur - t_prev;
      mu[k + 1] += t_next;
      t_prev = t_cur;
      t_cur = t_next;
    }
  }
  for (double& m : mu)
    m /= static_cast<double>(ev.size());
  return mu;
}

std::vector<std::pair<double, double>> read_dos(const std::string& path) {
  std::ifstream f(path);
  if (!f)
    throw std::runtime_error("cannot open " + path);
  std::string line;
  std::getline(f, line);
  std::vector<std::pair<double, double>> dos;
  double e, rho;
  char comma;
  while (f >> e >> comma >> rho)
    dos.emplace_back(e, rho);
  if (dos.empty())
    throw std::runtime_error("empty DOS file: " + path);
  return dos;
}

double max_dos_diff(const std::vector<std::pair<double, double>>& a,
                    const std::vector<std::pair<double, double>>& b) {
  if (a.size() != b.size())
    throw std::runtime_error("max_dos_diff: size mismatch");
  double worst = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    worst = std::max(worst, std::abs(a[k].first - b[k].first));
    worst = std::max(worst, std::abs(a[k].second - b[k].second));
  }
  return worst;
}

void legendre_and_derivative(int n, double x, double& p, double& dp) {
  double pm1 = 1.0;
  p = x;
  for (int k = 2; k <= n; ++k) {
    const double pk = ((2.0 * k - 1.0) * x * p - (k - 1.0) * pm1) / k;
    pm1 = p;
    p = pk;
  }
  dp = n * (x * p - pm1) / (x * x - 1.0);
}

// Moments of the atomic-limit disorder average. On [-1,1], Gauss-Legendre
// weights integrate dx; the box map and the two signed Nambu branches each
// contribute a factor 1/2, hence weight/4 for each branch.
std::vector<double> atomic_moments(double mu, double delta, double width,
                                   double a, double b, int n_cheb,
                                   int n_nodes) {
  std::vector<double> out(n_cheb + 1, 0.0);
  for (int j = 0; j < n_nodes; ++j) {
    double x = std::cos(kPi * (j + 0.75) / (n_nodes + 0.5));
    bool converged = false;
    for (int iter = 0; iter < 100; ++iter) {
      double p, dp;
      legendre_and_derivative(n_nodes, x, p, dp);
      const double dx = p / dp;
      x -= dx;
      if (std::abs(dx) < 1e-15) {
        converged = true;
        break;
      }
    }
    if (!converged)
      throw std::runtime_error("atomic_moments: Gauss-Legendre did not converge");
    double p, dp;
    legendre_and_derivative(n_nodes, x, p, dp);
    const double weight = 2.0 / ((1.0 - x * x) * dp * dp);
    const double mu_site = mu + 0.5 * width * x;
    const double energy = std::sqrt(mu_site * mu_site + delta * delta);
    for (int branch = 0; branch < 2; ++branch) {
      const double e = branch == 0 ? energy : -energy;
      const double y = (e - b) / a;
      const double norm = 0.25 * weight;
      double t_prev = 1.0, t_cur = y;
      out[0] += norm * t_prev;
      out[1] += norm * t_cur;
      for (int k = 1; k < n_cheb; ++k) {
        const double t_next = 2.0 * y * t_cur - t_prev;
        out[k + 1] += norm * t_next;
        t_prev = t_cur;
        t_cur = t_next;
      }
    }
  }
  return out;
}

void sample_stats(const std::vector<std::vector<double>>& samples, int begin,
                  int end, std::vector<double>& mean,
                  std::vector<double>& variance) {
  if (begin < 0 || end <= begin || end > static_cast<int>(samples.size()))
    throw std::invalid_argument("sample_stats: invalid range");
  const std::size_t count = static_cast<std::size_t>(end - begin);
  mean.assign(samples[0].size(), 0.0);
  variance.assign(samples[0].size(), 0.0);
  for (int r = begin; r < end; ++r) {
    if (samples[r].size() != mean.size())
      throw std::runtime_error("sample_stats: ragged samples");
    for (std::size_t k = 0; k < mean.size(); ++k)
      mean[k] += samples[r][k];
  }
  for (double& m : mean)
    m /= count;
  if (count == 1)
    return;
  for (int r = begin; r < end; ++r)
    for (std::size_t k = 0; k < mean.size(); ++k) {
      const double d = samples[r][k] - mean[k];
      variance[k] += d * d;
    }
  for (double& v : variance)
    v /= count - 1;
}

struct ZSummary {
  double max_abs = 0.0;
  double mean_square = 0.0;
  int count = 0;
  int nonzero_at_zero_se = 0;
};

void add_z(double diff, double se, ZSummary& z) {
  if (se == 0.0) {
    if (diff != 0.0)
      ++z.nonzero_at_zero_se;
    return;
  }
  const double value = diff / se;
  z.max_abs = std::max(z.max_abs, std::abs(value));
  z.mean_square += value * value;
  ++z.count;
}

bool z_gate_passes(const ZSummary& z) {
  return z.count > 0 && z.nonzero_at_zero_se == 0 && z.max_abs <= 6.0 &&
         z.mean_square <= 2.0;
}

ZSummary reference_z(const std::vector<std::vector<double>>& samples,
                     const std::vector<double>& reference,
                     std::size_t first_column) {
  std::vector<double> mean, variance;
  sample_stats(samples, 0, static_cast<int>(samples.size()), mean, variance);
  if (reference.size() != mean.size())
    throw std::runtime_error("reference_z: size mismatch");
  ZSummary z;
  const double n = static_cast<double>(samples.size());
  for (std::size_t k = first_column; k < mean.size(); ++k)
    add_z(mean[k] - reference[k], std::sqrt(variance[k] / n), z);
  z.mean_square = z.count > 0 ? z.mean_square / z.count : 0.0;
  return z;
}

ZSummary split_half_z(const std::vector<std::vector<double>>& samples,
                      std::size_t first_column) {
  if (samples.size() % 2 != 0)
    throw std::invalid_argument("split_half_z: even sample count required");
  const int half = static_cast<int>(samples.size() / 2);
  std::vector<double> m1, v1, m2, v2;
  sample_stats(samples, 0, half, m1, v1);
  sample_stats(samples, half, 2 * half, m2, v2);
  ZSummary z;
  for (std::size_t k = first_column; k < m1.size(); ++k) {
    const double se = std::sqrt(v1[k] / half + v2[k] / half);
    add_z(m1[k] - m2[k], se, z);
  }
  z.mean_square = z.count > 0 ? z.mean_square / z.count : 0.0;
  return z;
}

double integrate(const std::vector<std::pair<double, double>>& dos) {
  double out = 0.0;
  for (std::size_t k = 1; k < dos.size(); ++k)
    out += 0.5 * (dos[k].second + dos[k - 1].second) *
           (dos[k].first - dos[k - 1].first);
  return out;
}

double window_weight(const std::vector<std::pair<double, double>>& dos,
                     double half_window) {
  double out = 0.0;
  for (std::size_t k = 1; k < dos.size(); ++k)
    if (std::abs(dos[k - 1].first) <= half_window &&
        std::abs(dos[k].first) <= half_window)
      out += 0.5 * (dos[k - 1].second + dos[k].second) *
             (dos[k].first - dos[k - 1].first);
  return out;
}

double mean_phs_asymmetry(const std::vector<std::pair<double, double>>& dos) {
  double out = 0.0;
  const std::size_t n = dos.size();
  for (std::size_t k = 0; k < n; ++k)
    out += std::abs(dos[k].second - dos[n - 1 - k].second);
  return out / n;
}

void print_z(const char* name, const ZSummary& z, char* buf, std::size_t size) {
  std::snprintf(buf, size,
                "max|z| = %.4f, mean(z^2) = %.4f over %d values; "
                "gates <= 6 and <= 2, zero-se mismatches = %d",
                z.max_abs, z.mean_square, z.count, z.nonzero_at_zero_se);
  check(z_gate_passes(z), name, buf);
}

} // namespace

int main() {
  char buf[384];
  constexpr double width = 0.4;

  // ---------- R6-D: fixed-disordered builder and ED controls ----------
  {
    bdg::BdgParams p;
    p.L = 4;
    p.t = 1.0;
    p.mu = 0.0;
    p.delta = 0.3;
    p.boundary = bdg::Boundary::Open;
    p.mu_offset = bdg::box_mu_offsets(p.L, width, kDisorderSeed);
    check(p.mu_offset == bdg::box_mu_offsets(p.L, width, kDisorderSeed),
          "R6 fixed disorder seed", "offsets reproduce bitwise");
    const bdg::CsrMatrix H = bdg::bdg_square_lattice(p);
    const int N = p.L * p.L;
    double dd = 0.0;
    for (int s = 0; s < N; ++s) {
      const double mu_s = p.mu + p.mu_offset[s];
      dd = std::max(dd, std::abs(diagonal(H, s) + mu_s));
      dd = std::max(dd, std::abs(diagonal(H, N + s) - mu_s));
    }
    std::snprintf(buf, sizeof buf, "max diagonal error = %.3e, gate = 0", dd);
    check(dd == 0.0, "R6-D disordered particle/hole diagonals", buf);

    const auto ev = bdg::exact_eigenvalues(H);
    double phs = 0.0;
    for (int k = 0; k < 2 * N; ++k)
      phs = std::max(phs, std::abs(ev[k] + ev[2 * N - 1 - k]));
    std::snprintf(buf, sizeof buf, "max|E_k + E_2N-1-k| = %.3e, gate < 1e-12",
                  phs);
    check(phs < 1e-12, "R6-D fixed-disorder PHS, L=4", buf);

    p.delta = 0.0;
    const bdg::CsrMatrix H0 = bdg::bdg_square_lattice(p);
    const auto ev0 = bdg::exact_eigenvalues(H0);
    const auto evh = bdg::exact_eigenvalues(upper_block(H0, N));
    const double d0 = max_abs_diff(ev0, merge_pm(evh));
    std::snprintf(buf, sizeof buf, "max diff vs merged +/-spec(h) = %.3e, "
                  "gate < 1e-13", d0);
    check(d0 < 1e-13, "R6-D disordered delta=0 normal limit, L=4", buf);

    bdg::BdgParams pr = p;
    pr.mu_offset.clear();
    pr.delta = 0.3;
    bdg::KpmParams kr;
    kr.n_cheb = 16;
    kr.n_random = 2;
    kr.a = std::sqrt(std::pow(4.0 * pr.t + std::abs(pr.mu) + 0.5 * width, 2) +
                     std::pow(2.0 * pr.delta, 2));
    bdg::DisorderParams dr;
    dr.width = width;
    dr.n_realizations = 2;
    dr.seed = kDisorderSeed;
    const auto repeat = bdg::disorder_averaged_dos(pr, kr, dr, 32);
    const auto repeat_again = bdg::disorder_averaged_dos(pr, kr, dr, 32);
    check(repeat.realization_moments == repeat_again.realization_moments &&
              repeat.moments == repeat_again.moments &&
              max_dos_diff(repeat.dos, repeat_again.dos) == 0.0,
          "R6 fixed two-realization ensemble seed",
          "q=0,1 moments and DOS reproduce bitwise");
  }

  {
    bdg::BdgParams p;
    p.L = 6;
    p.t = 1.0;
    p.mu = 0.0;
    p.delta = 0.3;
    p.boundary = bdg::Boundary::Open;
    bdg::KpmParams kp;
    kp.n_cheb = 64;
    kp.n_random = 32;
    kp.a = std::sqrt(std::pow(4.0 * p.t + std::abs(p.mu) + 0.5 * width, 2) +
                     std::pow(2.0 * p.delta, 2));
    kp.b = 0.0;
    bdg::DisorderParams disorder;
    disorder.width = width;
    disorder.n_realizations = 1;
    disorder.seed = kDisorderSeed;
    const auto run = bdg::disorder_averaged_dos(p, kp, disorder, 128);

    bdg::BdgParams pd = p;
    pd.mu_offset = bdg::box_mu_offsets(p.L, width, kDisorderSeed);
    const auto ev = bdg::exact_eigenvalues(bdg::bdg_square_lattice(pd));
    double emax = 0.0;
    for (double e : ev)
      emax = std::max(emax, std::abs(e));
    std::snprintf(buf, sizeof buf, "max|E| = %.12f <= a = %.12f", emax, kp.a);
    check(emax <= kp.a, "R6-D disordered spectral bound, L=6", buf);

    const auto exact = ed_moments(ev, kp.a, kp.b, kp.n_cheb);
    int argmax = 0;
    const double linf = max_abs_diff(run.moments, exact, &argmax);
    const int N = p.L * p.L;
    const double sigma = 1.0 / std::sqrt(2.0 * (2.0 * N) * kp.n_random);
    std::snprintf(buf, sizeof buf,
                  "linf = %.4e at n = %d (%.2f sigma), gate <= 4 sigma %.4e",
                  linf, argmax, linf / sigma, 4.0 * sigma);
    check(linf <= 4.0 * sigma, "R6-D disordered KPM moments vs ED, L=6", buf);
  }
  if (finish_if_failed())
    return 1;

  // ---------- R6-C: exact recovery of the committed R3 clean DOS ----------
  {
    bdg::BdgParams p;
    p.L = 128;
    p.t = 1.0;
    p.mu = 0.0;
    p.delta = 0.2;
    p.boundary = bdg::Boundary::Periodic;
    bdg::KpmParams kp;
    kp.n_cheb = 2000;
    kp.n_random = 4;
    kp.a = std::sqrt(std::pow(4.0 * p.t + std::abs(p.mu), 2) +
                     std::pow(2.0 * p.delta, 2));
    kp.b = 0.0;
    bdg::DisorderParams disorder;
    disorder.width = 0.0;
    disorder.n_realizations = 1;
    disorder.seed = kDisorderSeed;
    const auto clean = bdg::disorder_averaged_dos(p, kp, disorder, 1024);
    const auto reference = read_dos(std::string(BDG_DATA_DIR) +
                                    "/dos_swave_L128.csv");
    const double diff = max_dos_diff(clean.dos, reference);
    std::snprintf(buf, sizeof buf,
                  "max |energy/DOS difference| = %.3e, exact recovery gate = 0",
                  diff);
    check(diff == 0.0, "R6-C W=0 reproduces the R3 clean CSV", buf);
  }
  if (finish_if_failed())
    return 1;

  // ---------- R6-A: nonzero-disorder atomic analytic control ----------
  bdg::DisorderParams production_disorder;
  production_disorder.width = width;
  production_disorder.n_realizations = 32;
  production_disorder.seed = kDisorderSeed;
  {
    bdg::BdgParams p;
    p.L = 32;
    p.t = 0.0;
    p.mu = 0.0;
    p.delta = 0.2;
    p.boundary = bdg::Boundary::Open;
    bdg::KpmParams kp;
    kp.n_cheb = 128;
    kp.n_random = 4;
    kp.a = std::sqrt(std::pow(4.0 * p.t + std::abs(p.mu) + 0.5 * width, 2) +
                     std::pow(2.0 * p.delta, 2));
    kp.b = 0.0;
    const auto atomic = bdg::disorder_averaged_dos(p, kp, production_disorder, 512);
    const auto q256 = atomic_moments(p.mu, p.delta, width, kp.a, kp.b,
                                     kp.n_cheb, 256);
    const auto q512 = atomic_moments(p.mu, p.delta, width, kp.a, kp.b,
                                     kp.n_cheb, 512);
    const double dq = max_abs_diff(q256, q512);
    std::snprintf(buf, sizeof buf,
                  "linf|Q256 - Q512| = %.3e, gate < 1e-12", dq);
    check(dq < 1e-12, "R6-A atomic quadrature convergence", buf);
    const double mu2 = 2.0 * (p.delta * p.delta + width * width / 12.0) /
                           (kp.a * kp.a) -
                       1.0;
    const double dmu2 = std::abs(q512[2] - mu2);
    std::snprintf(buf, sizeof buf,
                  "|Q512 mu_2 - closed form| = %.3e, gate < 1e-12", dmu2);
    check(dmu2 < 1e-12, "R6-A atomic second moment", buf);
    const ZSummary z = reference_z(atomic.realization_moments, q512, 1);
    print_z("R6-A random-box average vs atomic oracle", z, buf, sizeof buf);
    std::printf("[info] atomic int rho dE = %.8f, mean PHS asymmetry = %.4e\n",
                integrate(atomic.dos), mean_phs_asymmetry(atomic.dos));
  }
  if (finish_if_failed())
    return 1;

  // ---------- R6 production: disordered DOS and fixed split-half gates ----------
  bdg::BdgParams p;
  p.L = 32;
  p.t = 1.0;
  p.mu = 0.0;
  p.delta = 0.2;
  p.boundary = bdg::Boundary::Periodic;
  bdg::KpmParams kp;
  kp.n_cheb = 2000;
  kp.n_random = 4;
  kp.a = std::sqrt(std::pow(4.0 * p.t + std::abs(p.mu) + 0.5 * width, 2) +
                   std::pow(2.0 * p.delta, 2));
  kp.b = 0.0;
  const int n_grid = 1024;
  const auto run = bdg::disorder_averaged_dos(p, kp, production_disorder, n_grid);
  const auto g = bdg::jackson_kernel(kp.n_cheb);

  const ZSummary moment_z = split_half_z(run.realization_moments, 1);
  print_z("R6-S split-half moments", moment_z, buf, sizeof buf);

  std::vector<std::vector<double>> rho_samples;
  rho_samples.reserve(run.realization_moments.size());
  for (const auto& moments : run.realization_moments) {
    const auto dos = bdg::kpm_dos(moments, g, kp.a, kp.b, n_grid);
    std::vector<double> rho;
    rho.reserve(dos.size());
    for (const auto& point : dos)
      rho.push_back(point.second);
    rho_samples.push_back(std::move(rho));
  }
  const ZSummary dos_z = split_half_z(rho_samples, 0);
  print_z("R6-S split-half reconstructed DOS", dos_z, buf, sizeof buf);

  std::vector<double> m1, v1, m2, v2, mean_rho, var_rho;
  sample_stats(rho_samples, 0, 16, m1, v1);
  sample_stats(rho_samples, 16, 32, m2, v2);
  sample_stats(rho_samples, 0, 32, mean_rho, var_rho);
  double l1 = 0.0;
  for (std::size_t k = 1; k < run.dos.size(); ++k) {
    const double d0 = std::abs(m1[k - 1] - m2[k - 1]);
    const double d1 = std::abs(m1[k] - m2[k]);
    l1 += 0.5 * (d0 + d1) * (run.dos[k].first - run.dos[k - 1].first);
  }
  double mean_se = 0.0, max_se = 0.0;
  for (double v : var_rho) {
    const double se = std::sqrt(v / 32.0);
    mean_se += se;
    max_se = std::max(max_se, se);
  }
  mean_se /= var_rho.size();
  const double w = kPi * kp.a / kp.n_cheb;
  int positive_peak = -1, negative_peak = -1;
  for (int k = 0; k < static_cast<int>(run.dos.size()); ++k) {
    if (run.dos[k].first > 0.0 &&
        (positive_peak < 0 || run.dos[k].second > run.dos[positive_peak].second))
      positive_peak = k;
    if (run.dos[k].first < 0.0 &&
        (negative_peak < 0 || run.dos[k].second > run.dos[negative_peak].second))
      negative_peak = k;
  }
  if (positive_peak < 0 || negative_peak < 0)
    throw std::runtime_error("production shape: missing positive/negative DOS grid");
  std::printf("[info] production W = %.3f, a = %.9f, w = %.6e, w/delta = %.5f\n",
              width, kp.a, w, w / p.delta);
  std::printf("[info] production grid weight |E| <= delta = %.8e; global DOS "
              "maxima at E = %+.8f (rho = %.8f) and E = %+.8f (rho = %.8f); "
              "shape diagnostics only, never gated\n",
              window_weight(run.dos, p.delta),
              run.dos[positive_peak].first, run.dos[positive_peak].second,
              run.dos[negative_peak].first, run.dos[negative_peak].second);
  std::printf("[info] split-half DOS L1 = %.6e; full-mean DOS standard error "
              "mean = %.6e, max = %.6e (diagnostics only)\n",
              l1, mean_se, max_se);
  std::printf("[info] production int rho dE = %.8f, mean PHS asymmetry = %.6e "
              "(diagnostics only)\n",
              integrate(run.dos), mean_phs_asymmetry(run.dos));

  std::printf("%s (%d failure%s)\n",
              failures == 0 ? "ALL CHECKS PASSED" : "FAILURES", failures,
              failures == 1 ? "" : "s");
  return failures == 0 ? 0 : 1;
}
