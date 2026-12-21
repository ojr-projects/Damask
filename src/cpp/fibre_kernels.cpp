#include "fibre_kernels.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace damask {
namespace {

constexpr int kMaxHalfCells = 1 << (kMaxFibreDim - 1);  // 128 for d <= 8

// Thread-safe (C++11 magic static) precomputed lgamma(n + 1) lookup table
// for 0 <= n <= kLgammaLutMax (100,000).
const std::vector<double>& get_lgamma_lut() {
    static const std::vector<double> lut = []() {
        std::vector<double> v(static_cast<std::size_t>(kLgammaLutMax) + 1);
        for (std::int64_t n = 0; n <= kLgammaLutMax; ++n) {
            v[static_cast<std::size_t>(n)] = std::lgamma(static_cast<double>(n) + 1.0);
        }
        return v;
    }();
    return lut;
}

inline double lgamma_n_plus_1(std::int64_t n, const double* lut) noexcept {
    if (n <= kLgammaLutMax) {
        return lut[static_cast<std::size_t>(n)];
    }
    return std::lgamma(static_cast<double>(n) + 1.0);
}

// Accurate evaluation of log(1 + u) - u without catastrophic cancellation for |u| << 1.
inline double log1p_minus_x(double u) noexcept {
    if (std::abs(u) < 1e-3) {
        const double u2 = u * u;
        return u2 * (-0.5 + u * ((1.0 / 3.0) + u * (-0.25 + u * (0.2 + u * ((-1.0 / 6.0) + u / 7.0)))));
    }
    return std::log1p(u) - u;
}

// Asymptotic Bernoulli remainder of lgamma(x) for x >= 30 (error < 1e-16).
inline double stirling_rem(double x) noexcept {
    const double inv = 1.0 / x;
    const double inv2 = inv * inv;
    return inv * ((1.0 / 12.0) + inv2 * ((-1.0 / 360.0) + inv2 * ((1.0 / 1260.0) - inv2 / 1680.0)));
}

// Cancellation-free evaluation of lgamma(b) - lgamma(b + d) for min(b, b + d) >= 30.
inline double lgamma_neg_diff_stirling(double b, double d) noexcept {
    const double a = b + d;
    const double u = d / b;
    return -(d * std::log(b) + b * log1p_minus_x(u) + (d - 0.5) * std::log1p(u) +
             (stirling_rem(a) - stirling_rem(b)));
}

inline void kahan_add(double& sum, double& comp, double val) noexcept {
    const double y = val - comp;
    const double t = sum + y;
    comp = (t - sum) - y;
    sum = t;
}

struct FibreWorkspace {
    std::vector<double> right_rel;
    std::vector<double> right_dlw;
    std::vector<double> right_suf;
    std::vector<double> left_rel;
    std::vector<double> left_dlw;
    std::vector<double> left_suf;
};

struct FibreSolver {
    int half = 0;
    std::int64_t pos[kMaxHalfCells]{};
    std::int64_t neg[kMaxHalfCells]{};
    std::int64_t t_min = 0;
    std::int64_t t_max = 0;
    std::int64_t t_mode = 0;
    std::int64_t t_minus = 0;
    std::int64_t t_plus = 0;
    double sum_kept = 1.0;
    double log_z_rel = 0.0;
    double rem_right_end = 0.0;
    double rem_left_end = 0.0;
    const double* lgamma_lut = nullptr;
    FibreWorkspace* ws = nullptr;

    // log r(t) = log w(t + 1) - log w(t) = sum_k log((neg_k - t) / (pos_k + t + 1)).
    // Strictly decreasing on [t_min, t_max - 1].
    double log_r(std::int64_t t) const noexcept {
        double s = 0.0;
        for (int k = 0; k < half; ++k) {
            const double num = static_cast<double>(neg[k] - t);
            const double den = static_cast<double>(pos[k] + t + 1);
            s += std::log(num / den);
        }
        return s;
    }

    // Cancellation-free log w(t) - log w(t_ref) for arbitrary t in [t_min, t_max].
    // Assumes pos[0..half-1] and neg[0..half-1] are sorted ascending so matching
    // scales pair cleanly even on mixed tiny (<30) and huge (10^9) count tables.
    double delta_lw_direct(std::int64_t t, std::int64_t t_ref) const noexcept {
        const std::int64_t dt_i = t - t_ref;
        if (dt_i == 0) {
            return 0.0;
        }
        std::int64_t max_arg = 0;
        for (int k = 0; k < half; ++k) {
            const std::int64_t bp = pos[k] + t_ref + 1;
            const std::int64_t ap = pos[k] + t + 1;
            const std::int64_t bn = neg[k] - t_ref + 1;
            const std::int64_t an = neg[k] - t + 1;
            max_arg = std::max({max_arg, bp, ap, bn, an});
        }

        // Fast exact LUT path for small counts where lgamma(n) has < 5e-13 ULP.
        if (max_arg <= 500) {
            double s = 0.0;
            for (int k = 0; k < half; ++k) {
                s += (lgamma_lut[static_cast<std::size_t>(pos[k] + t_ref)] -
                      lgamma_lut[static_cast<std::size_t>(pos[k] + t)]) +
                     (lgamma_lut[static_cast<std::size_t>(neg[k] - t_ref)] -
                      lgamma_lut[static_cast<std::size_t>(neg[k] - t)]);
            }
            return s;
        }

        // Per-pair / per-cell Stirling difference: pairs with min >= 30 use paired
        // Stirling (cancelling dt * log(bn/bp)), single huge cells with min >= 30 use
        // per-cell Stirling, and small cells (< 30) use exact lgamma LUT / fallback.
        const double dt = static_cast<double>(dt_i);
        double s = 0.0;
        for (int k = 0; k < half; ++k) {
            const std::int64_t p_ref = pos[k] + t_ref;
            const std::int64_t p_cur = pos[k] + t;
            const std::int64_t n_ref = neg[k] - t_ref;
            const std::int64_t n_cur = neg[k] - t;
            const std::int64_t bp_i = p_ref + 1;
            const std::int64_t ap_i = p_cur + 1;
            const std::int64_t bn_i = n_ref + 1;
            const std::int64_t an_i = n_cur + 1;

            const bool pos_stirling = (std::min(bp_i, ap_i) >= 30);
            const bool neg_stirling = (std::min(bn_i, an_i) >= 30);

            if (pos_stirling && neg_stirling) {
                const double bp = static_cast<double>(bp_i);
                const double bn = static_cast<double>(bn_i);
                const double ap = static_cast<double>(ap_i);
                const double an = static_cast<double>(an_i);
                const double up = dt / bp;
                const double un = -dt / bn;
                s += dt * std::log(bn / bp);
                s -= (bp * log1p_minus_x(up) + (dt - 0.5) * std::log1p(up) +
                      (stirling_rem(ap) - stirling_rem(bp)));
                s -= (bn * log1p_minus_x(un) + (-dt - 0.5) * std::log1p(un) +
                      (stirling_rem(an) - stirling_rem(bn)));
            } else {
                if (pos_stirling) {
                    s += lgamma_neg_diff_stirling(static_cast<double>(bp_i), dt);
                } else {
                    s += lgamma_n_plus_1(p_ref, lgamma_lut) - lgamma_n_plus_1(p_cur, lgamma_lut);
                }
                if (neg_stirling) {
                    s += lgamma_neg_diff_stirling(static_cast<double>(bn_i), -dt);
                } else {
                    s += lgamma_n_plus_1(n_ref, lgamma_lut) - lgamma_n_plus_1(n_cur, lgamma_lut);
                }
            }
        }
        return s;
    }

    double delta_lw(std::int64_t t) const noexcept {
        if (t == t_mode) {
            return 0.0;
        }
        if (t > t_mode && t <= t_plus) {
            return ws->right_dlw[static_cast<std::size_t>(t - t_mode)];
        }
        if (t < t_mode && t >= t_minus) {
            return ws->left_dlw[static_cast<std::size_t>(t_mode - t)];
        }
        return delta_lw_direct(t, t_mode);
    }

    double right_tail(std::int64_t t_q) const noexcept {
        if (t_q > t_max) {
            return 0.0;
        }
        if (t_q <= t_min) {
            return 1.0;
        }
        if (t_q == t_max) {
            return std::clamp(std::exp(delta_lw(t_max) - log_z_rel), 0.0, 1.0);
        }
        if (t_q < t_mode) {
            if (t_q - 1 >= t_minus) {
                const std::size_t idx = static_cast<std::size_t>(t_mode - (t_q - 1));
                return std::clamp(1.0 - ws->left_suf[idx] / sum_kept, 0.0, 1.0);
            }
            return std::clamp(1.0 - left_tail(t_q - 1), 0.0, 1.0);
        }
        if (t_q <= t_plus) {
            const std::size_t j = static_cast<std::size_t>(t_q - t_mode);
            const double suf = ws->right_suf[j];
            if (t_plus == t_max || rem_right_end <= 1e-15 * suf) {
                return std::clamp(suf / sum_kept, 0.0, 1.0);
            }
        }
        // Anchored outward summation from t_q for deep-tail relative precision.
        const double dlw_q = delta_lw(t_q);
        double s = 1.0;
        double d = 0.0;
        double c = 0.0;
        std::int64_t t = t_q;
        while (t < t_max) {
            const double lr = log_r(t);
            if (lr < 0.0) {
                const double r_cur = std::exp(lr);
                const double rem = std::exp(d) * r_cur / (-std::expm1(lr));
                if (rem < kTailRemainderTol * s) {
                    break;
                }
            }
            kahan_add(d, c, lr);
            s += std::exp(d);
            ++t;
        }
        return std::clamp(std::exp(dlw_q + std::log(s) - log_z_rel), 0.0, 1.0);
    }

    double left_tail(std::int64_t t_q) const noexcept {
        if (t_q < t_min) {
            return 0.0;
        }
        if (t_q >= t_max) {
            return 1.0;
        }
        if (t_q == t_min) {
            return std::clamp(std::exp(delta_lw(t_min) - log_z_rel), 0.0, 1.0);
        }
        if (t_q > t_mode) {
            if (t_q + 1 <= t_plus) {
                const std::size_t idx = static_cast<std::size_t>((t_q + 1) - t_mode);
                return std::clamp(1.0 - ws->right_suf[idx] / sum_kept, 0.0, 1.0);
            }
            return std::clamp(1.0 - right_tail(t_q + 1), 0.0, 1.0);
        }
        if (t_q >= t_minus) {
            const std::size_t j = static_cast<std::size_t>(t_mode - t_q);
            const double suf = ws->left_suf[j];
            if (t_minus == t_min || rem_left_end <= 1e-15 * suf) {
                return std::clamp(suf / sum_kept, 0.0, 1.0);
            }
        }
        const double dlw_q = delta_lw(t_q);
        double s = 1.0;
        double d = 0.0;
        double c = 0.0;
        std::int64_t t = t_q;
        while (t > t_min) {
            const double lq = -log_r(t - 1);
            if (lq < 0.0) {
                const double q_cur = std::exp(lq);
                const double rem = std::exp(d) * q_cur / (-std::expm1(lq));
                if (rem < kTailRemainderTol * s) {
                    break;
                }
            }
            kahan_add(d, c, lq);
            s += std::exp(d);
            --t;
        }
        return std::clamp(std::exp(dlw_q + std::log(s) - log_z_rel), 0.0, 1.0);
    }

    double minlike_le(double thresh) const noexcept {
        if (thresh >= 0.0) {
            return 1.0;
        }
        double p_left = 0.0;
        if (t_min < t_mode && delta_lw(t_min) <= thresh) {
            std::int64_t lo = t_min;
            std::int64_t hi = t_mode - 1;
            while (lo < hi) {
                const std::int64_t mid = lo + (hi - lo + 1) / 2;
                if (delta_lw(mid) <= thresh) {
                    lo = mid;
                } else {
                    hi = mid - 1;
                }
            }
            p_left = left_tail(lo);
        }

        double p_right = 0.0;
        if (t_max > t_mode && delta_lw(t_max) <= thresh) {
            std::int64_t lo = t_mode + 1;
            std::int64_t hi = t_max;
            while (lo < hi) {
                const std::int64_t mid = lo + (hi - lo) / 2;
                if (delta_lw(mid) <= thresh) {
                    hi = mid;
                } else {
                    lo = mid + 1;
                }
            }
            p_right = right_tail(lo);
        }

        return std::clamp(p_left + p_right, 0.0, 1.0);
    }

    Fibre1DResult solve(
        const std::int64_t* table_2r,
        int d,
        FibreAlternative alt,
        TwoSidedMethod ts_method,
        bool mid_p,
        bool compute_tarone_pmin) {
        const int n_cells = 1 << d;
        half = n_cells >> 1;
        const int d_parity = d & 1;

        int p_idx = 0;
        int n_idx = 0;

        for (int idx = 0; idx < n_cells; ++idx) {
            const std::int64_t val = table_2r[idx];
            if (val < 0) {
                throw std::invalid_argument("table_2r must contain non-negative integer counts");
            }
            const int pc = std::popcount(static_cast<unsigned int>(idx));
            if ((pc & 1) == d_parity) {
                pos[p_idx++] = val;
            } else {
                neg[n_idx++] = val;
            }
        }

        std::sort(pos, pos + half);
        std::sort(neg, neg + half);

        t_min = -pos[0];
        t_max = neg[0];

        // Degenerate 1-point fibre.
        if (t_min == t_max) {
            double p_val = 1.0;
            if (mid_p) {
                p_val = (alt == FibreAlternative::TwoSided && ts_method == TwoSidedMethod::Doubled)
                            ? 1.0
                            : 0.5;
            }
            const double p_min = compute_tarone_pmin ? 1.0 : std::numeric_limits<double>::quiet_NaN();
            return Fibre1DResult{p_val, p_min, t_min, t_max, t_min, 0.0};
        }

        // Exact O(2^{d-1} * log(t_max - t_min + 1)) binary mode search.
        if (log_r(t_min) <= 0.0) {
            t_mode = t_min;
        } else if (log_r(t_max - 1) >= 0.0) {
            t_mode = t_max;
        } else {
            std::int64_t lo = t_min;
            std::int64_t hi = t_max - 1;
            while (lo < hi) {
                const std::int64_t mid = lo + (hi - lo) / 2;
                if (log_r(mid) >= 0.0) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            t_mode = lo;
        }

        // Mode-centered outward expansion with geometric remainder bounds < 1e-16 * sum_kept.
        ws->right_rel.clear();
        ws->right_dlw.clear();
        ws->right_rel.push_back(1.0);
        ws->right_dlw.push_back(0.0);

        double sum_right = 1.0;
        double delta = 0.0;
        double comp = 0.0;
        rem_right_end = 0.0;
        std::int64_t t = t_mode;
        while (t < t_max) {
            const double lr = log_r(t);
            const double rel_cur = ws->right_rel.back();
            if (lr < 0.0) {
                const double r_cur = std::exp(lr);
                const double rem = rel_cur * r_cur / (-std::expm1(lr));
                if (rem < kTailRemainderTol * sum_right) {
                    rem_right_end = rem;
                    break;
                }
            }
            kahan_add(delta, comp, lr);
            const double d_clamped = (delta > 0.0) ? 0.0 : delta;
            const double rel_next = std::exp(d_clamped);
            ws->right_dlw.push_back(d_clamped);
            ws->right_rel.push_back(rel_next);
            sum_right += rel_next;
            ++t;
        }
        t_plus = t;

        ws->left_rel.clear();
        ws->left_dlw.clear();
        ws->left_rel.push_back(1.0);
        ws->left_dlw.push_back(0.0);

        double sum_left = 0.0;
        delta = 0.0;
        comp = 0.0;
        rem_left_end = 0.0;
        t = t_mode;
        while (t > t_min) {
            const double lq = -log_r(t - 1);
            const double rel_cur = ws->left_rel.back();
            if (lq < 0.0) {
                const double q_cur = std::exp(lq);
                const double rem = rel_cur * q_cur / (-std::expm1(lq));
                if (rem < kTailRemainderTol * (sum_right + sum_left)) {
                    rem_left_end = rem;
                    break;
                }
            }
            kahan_add(delta, comp, lq);
            const double d_clamped = (delta > 0.0) ? 0.0 : delta;
            const double rel_next = std::exp(d_clamped);
            ws->left_dlw.push_back(d_clamped);
            ws->left_rel.push_back(rel_next);
            sum_left += rel_next;
            --t;
        }
        t_minus = t;

        // Build tail-to-mode suffix sums for smallest-to-largest accuracy.
        const std::size_t r_len = ws->right_rel.size();
        ws->right_suf.resize(r_len);
        ws->right_suf[r_len - 1] = ws->right_rel[r_len - 1];
        for (std::size_t j = r_len - 1; j > 0; --j) {
            ws->right_suf[j - 1] = ws->right_suf[j] + ws->right_rel[j - 1];
        }

        const std::size_t l_len = ws->left_rel.size();
        ws->left_suf.resize(l_len);
        ws->left_suf[l_len - 1] = ws->left_rel[l_len - 1];
        for (std::size_t j = l_len - 1; j > 0; --j) {
            ws->left_suf[j - 1] = ws->left_suf[j] + ws->left_rel[j - 1];
        }

        sum_kept = ws->right_suf[0] + (l_len > 1 ? ws->left_suf[1] : 0.0);
        log_z_rel = std::log(sum_kept);

        const double dlw_obs = delta_lw(0);
        const double log_p_obs = std::min(0.0, dlw_obs - log_z_rel);
        const double p_obs = std::exp(log_p_obs);

        double p_value = 1.0;
        double p_min_tarone = std::numeric_limits<double>::quiet_NaN();

        if (alt == FibreAlternative::Greater) {
            if (mid_p) {
                p_value = std::clamp(right_tail(1) + 0.5 * p_obs, 0.0, 1.0);
            } else {
                p_value = right_tail(0);
            }
            if (compute_tarone_pmin) {
                p_min_tarone = right_tail(t_max);
            }
        } else if (alt == FibreAlternative::Less) {
            if (mid_p) {
                p_value = std::clamp(left_tail(-1) + 0.5 * p_obs, 0.0, 1.0);
            } else {
                p_value = left_tail(0);
            }
            if (compute_tarone_pmin) {
                p_min_tarone = left_tail(t_min);
            }
        } else {
            // Two-sided
            if (ts_method == TwoSidedMethod::Doubled) {
                if (mid_p) {
                    const double p_g = std::clamp(right_tail(1) + 0.5 * p_obs, 0.0, 1.0);
                    const double p_l = std::clamp(left_tail(-1) + 0.5 * p_obs, 0.0, 1.0);
                    p_value = std::min(1.0, 2.0 * std::min(p_g, p_l));
                } else {
                    p_value = std::min(1.0, 2.0 * std::min(right_tail(0), left_tail(0)));
                }
                if (compute_tarone_pmin) {
                    p_min_tarone = std::min(1.0, 2.0 * std::min(left_tail(t_min), right_tail(t_max)));
                }
            } else {
                // Minlike
                if (mid_p) {
                    const double p_le = minlike_le(dlw_obs + kMinlikeTieTol);
                    const double p_lt = minlike_le(dlw_obs - kMinlikeTieTol);
                    p_value = std::clamp(0.5 * (p_le + p_lt), 0.0, 1.0);
                } else {
                    p_value = minlike_le(dlw_obs + kMinlikeTieTol);
                }
                if (compute_tarone_pmin) {
                    const double p_at_min = minlike_le(delta_lw(t_min) + kMinlikeTieTol);
                    const double p_at_max = minlike_le(delta_lw(t_max) + kMinlikeTieTol);
                    p_min_tarone = std::min(p_at_min, p_at_max);
                }
            }
        }

        return Fibre1DResult{p_value, p_min_tarone, t_min, t_max, t_mode, log_p_obs};
    }
};

inline void validate_fibre_args(int d, bool mid_p, bool compute_tarone_pmin) {
    if (d < kMinFibreDim || d > kMaxFibreDim) {
        throw std::invalid_argument(
            "exact_fibre_1d_kernel requires table dimension d in [2, 8], got d=" + std::to_string(d));
    }
    if (mid_p && compute_tarone_pmin) {
        throw std::invalid_argument(
            "mid_p=True cannot be combined with compute_tarone_pmin=True because mid-p values "
            "are NOT valid for strict Tarone FWER pruning; set compute_tarone_pmin=False");
    }
}

}  // namespace

void collapse_2r_i64(
    const std::int64_t* counts,
    int order,
    bool is_contrast,
    std::int32_t word_code,
    std::int64_t* out_table) {
    const int d = order + (is_contrast ? 1 : 0);
    if (order < 1 || d > kMaxFibreDim) {
        throw std::invalid_argument(
            "collapse_2r_i64 requires order >= 1 and resulting d <= 8");
    }
    const std::int32_t n_words = 1 << (2 * order);
    if (word_code < 0 || word_code >= n_words) {
        throw std::invalid_argument("word_code out of range [0, 4^order)");
    }

    const int n_out = 1 << d;
    std::fill_n(out_table, n_out, std::int64_t{0});

    const std::uint32_t w = static_cast<std::uint32_t>(word_code);

    if (!is_contrast) {
        for (std::uint32_t x = 0; x < static_cast<std::uint32_t>(n_words); ++x) {
            const std::uint32_t diff = x ^ w;
            // Bit 2*(order-1-j) of eq_even is 1 iff base j matches.
            const std::uint32_t eq_even = ~((diff | (diff >> 1)) & 0x55555555U);
            std::uint32_t m = 0;
            for (int j = 0; j < order; ++j) {
                const int shift = 2 * (order - 1 - j);
                m = (m << 1) | ((eq_even >> shift) & 1U);
            }
            out_table[m] += counts[x];
        }
    } else {
        for (std::uint32_t x = 0; x < static_cast<std::uint32_t>(n_words); ++x) {
            const std::uint32_t diff = x ^ w;
            const std::uint32_t eq_even = ~((diff | (diff >> 1)) & 0x55555555U);
            std::uint32_t m = 0;
            for (int j = 0; j < order; ++j) {
                const int shift = 2 * (order - 1 - j);
                m = (m << 1) | ((eq_even >> shift) & 1U);
            }
            const std::size_t src = static_cast<std::size_t>(x) * 2U;
            const std::size_t dst = static_cast<std::size_t>(m) * 2U;
            out_table[dst] += counts[src];
            out_table[dst + 1U] += counts[src + 1U];
        }
    }
}

Fibre1DResult exact_fibre_1d_kernel(
    const std::int64_t* table_2r,
    int d,
    FibreAlternative alt,
    TwoSidedMethod ts_method,
    bool mid_p,
    bool compute_tarone_pmin) {
    validate_fibre_args(d, mid_p, compute_tarone_pmin);
    const auto& lut = get_lgamma_lut();
    FibreWorkspace ws;
    FibreSolver solver;
    solver.lgamma_lut = lut.data();
    solver.ws = &ws;
    return solver.solve(table_2r, d, alt, ts_method, mid_p, compute_tarone_pmin);
}

void exact_fibre_batch_kernel(
    const std::int64_t* counts,
    int order,
    bool is_contrast,
    const std::int32_t* word_codes,
    std::size_t n_words,
    FibreAlternative alt,
    TwoSidedMethod ts_method,
    bool mid_p,
    bool compute_tarone_pmin,
    double* out_p_values,
    double* out_p_min_tarone) {
    const int d = order + (is_contrast ? 1 : 0);
    if (order < 1) {
        throw std::invalid_argument("order must be >= 1");
    }
    validate_fibre_args(d, mid_p, compute_tarone_pmin);

    const std::int32_t total_words = 1 << (2 * order);
    const std::size_t n_count_cells =
        static_cast<std::size_t>(total_words) * (is_contrast ? 2U : 1U);

    for (std::size_t i = 0; i < n_count_cells; ++i) {
        if (counts[i] < 0) {
            throw std::invalid_argument("counts must contain non-negative integers");
        }
    }
    for (std::size_t i = 0; i < n_words; ++i) {
        if (word_codes[i] < 0 || word_codes[i] >= total_words) {
            throw std::invalid_argument("word_codes entry out of range [0, 4^order)");
        }
    }

    if (n_words == 0) {
        return;
    }

    // Initialize lookup table once before spawning OpenMP threads.
    const double* lut_ptr = get_lgamma_lut().data();

#pragma omp parallel
    {
        FibreWorkspace ws;
        FibreSolver solver;
        solver.lgamma_lut = lut_ptr;
        solver.ws = &ws;
        std::int64_t table_buf[1 << kMaxFibreDim];

#pragma omp for schedule(dynamic, 16)
        for (std::size_t i = 0; i < n_words; ++i) {
            collapse_2r_i64(counts, order, is_contrast, word_codes[i], table_buf);
            const Fibre1DResult res =
                solver.solve(table_buf, d, alt, ts_method, mid_p, compute_tarone_pmin);
            out_p_values[i] = res.p_value;
            out_p_min_tarone[i] = res.p_min_tarone;
        }
    }
}

}  // namespace damask
