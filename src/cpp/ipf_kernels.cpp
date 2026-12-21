#include "ipf_kernels.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace damask {

namespace {

struct IPFScratch {
    std::vector<double> nn;
    std::vector<double> m;
    std::vector<double> m_prev;
    std::vector<double> targets;
    std::vector<double> alphas;
    std::vector<double> den_buf;
    std::vector<double> factor_buf;
    std::vector<double> sum_alpha;

    explicit IPFScratch(const IPFPlan& plan)
        : nn(plan.n_cells, 0.0),
          m(plan.n_cells, 0.0),
          m_prev(plan.n_cells, 0.0),
          targets(plan.total_alpha_size, 0.0),
          alphas(plan.total_alpha_size, 0.0),
          den_buf(std::max(plan.max_margin_size, plan.max_inner), 0.0),
          factor_buf(std::max(plan.max_margin_size, plan.max_inner), 1.0),
          sum_alpha(plan.n_cells, 0.0) {}
};

void compute_margin_sum(
    const MarginSpec& spec,
    const double* arr,
    std::size_t n_cells,
    double* out) {
    if (spec.is_single_sum_axis) {
        const std::size_t outer = spec.outer;
        const std::size_t axis_len = spec.axis_len;
        const std::size_t inner = spec.inner;
        if (inner == 1) {
            for (std::size_t o = 0; o < outer; ++o) {
                const double* base = arr + o * axis_len;
                double s = 0.0;
                for (std::size_t l = 0; l < axis_len; ++l) {
                    s += base[l];
                }
                out[o] = s;
            }
        } else {
            for (std::size_t o = 0; o < outer; ++o) {
                double* dst = out + o * inner;
                const std::size_t base = o * axis_len * inner;
                const double* first = arr + base;
                for (std::size_t in = 0; in < inner; ++in) {
                    dst[in] = first[in];
                }
                for (std::size_t l = 1; l < axis_len; ++l) {
                    const double* src = arr + base + l * inner;
                    for (std::size_t in = 0; in < inner; ++in) {
                        dst[in] += src[in];
                    }
                }
            }
        }
    } else {
        std::fill(out, out + spec.size, 0.0);
        const std::uint32_t* map = spec.cell_to_margin.data();
        for (std::size_t c = 0; c < n_cells; ++c) {
            out[map[c]] += arr[c];
        }
    }
}

void ipf_update_margin(
    const MarginSpec& spec,
    std::size_t n_cells,
    const double* target,
    double* m,
    double* alpha,
    double* den_buf,
    double* factor_buf) {
    const double neg_inf = -std::numeric_limits<double>::infinity();

    if (spec.is_single_sum_axis) {
        const std::size_t outer = spec.outer;
        const std::size_t axis_len = spec.axis_len;
        const std::size_t inner = spec.inner;

        if (inner == 1) {
            for (std::size_t o = 0; o < outer; ++o) {
                double* slice = m + o * axis_len;
                double den = 0.0;
                for (std::size_t l = 0; l < axis_len; ++l) {
                    den += slice[l];
                }
                const double num = target[o];
                if (num > 0.0 && den > 0.0) {
                    alpha[o] += std::log(num) - std::log(den);
                    const double ratio = num / den;
                    if (std::isfinite(ratio)) {
                        for (std::size_t l = 0; l < axis_len; ++l) {
                            slice[l] *= ratio;
                        }
                    } else {
                        for (std::size_t l = 0; l < axis_len; ++l) {
                            slice[l] = (slice[l] / den) * num;
                        }
                    }
                } else if (num == 0.0 && den > 0.0) {
                    alpha[o] = neg_inf;
                    for (std::size_t l = 0; l < axis_len; ++l) {
                        slice[l] = 0.0;
                    }
                }
            }
        } else {
            for (std::size_t o = 0; o < outer; ++o) {
                const std::size_t base = o * axis_len * inner;
                const double* first = m + base;
                for (std::size_t in = 0; in < inner; ++in) {
                    den_buf[in] = first[in];
                }
                for (std::size_t l = 1; l < axis_len; ++l) {
                    const double* src = m + base + l * inner;
                    for (std::size_t in = 0; in < inner; ++in) {
                        den_buf[in] += src[in];
                    }
                }

                const double* tgt_row = target + o * inner;
                double* alpha_row = alpha + o * inner;
                bool has_subnormal = false;

                for (std::size_t in = 0; in < inner; ++in) {
                    const double num = tgt_row[in];
                    const double den = den_buf[in];
                    if (num > 0.0 && den > 0.0) {
                        alpha_row[in] += std::log(num) - std::log(den);
                        const double ratio = num / den;
                        if (std::isfinite(ratio)) {
                            factor_buf[in] = ratio;
                        } else {
                            factor_buf[in] = -1.0;  // sentinel for subnormal safeguard
                            has_subnormal = true;
                        }
                    } else if (num == 0.0 && den > 0.0) {
                        alpha_row[in] = neg_inf;
                        factor_buf[in] = 0.0;
                    } else {
                        factor_buf[in] = 1.0;
                    }
                }

                if (!has_subnormal) {
                    for (std::size_t l = 0; l < axis_len; ++l) {
                        double* dst = m + base + l * inner;
                        for (std::size_t in = 0; in < inner; ++in) {
                            dst[in] *= factor_buf[in];
                        }
                    }
                } else {
                    for (std::size_t l = 0; l < axis_len; ++l) {
                        double* dst = m + base + l * inner;
                        for (std::size_t in = 0; in < inner; ++in) {
                            const double f = factor_buf[in];
                            if (f >= 0.0) {
                                dst[in] *= f;
                            } else {
                                dst[in] = (dst[in] / den_buf[in]) * tgt_row[in];
                            }
                        }
                    }
                }
            }
        }
    } else {
        std::fill(den_buf, den_buf + spec.size, 0.0);
        const std::uint32_t* map = spec.cell_to_margin.data();
        for (std::size_t c = 0; c < n_cells; ++c) {
            den_buf[map[c]] += m[c];
        }

        bool has_subnormal = false;
        for (std::size_t y = 0; y < spec.size; ++y) {
            const double num = target[y];
            const double den = den_buf[y];
            if (num > 0.0 && den > 0.0) {
                alpha[y] += std::log(num) - std::log(den);
                const double ratio = num / den;
                if (std::isfinite(ratio)) {
                    factor_buf[y] = ratio;
                } else {
                    factor_buf[y] = -1.0;
                    has_subnormal = true;
                }
            } else if (num == 0.0 && den > 0.0) {
                alpha[y] = neg_inf;
                factor_buf[y] = 0.0;
            } else {
                factor_buf[y] = 1.0;
            }
        }

        if (!has_subnormal) {
            for (std::size_t c = 0; c < n_cells; ++c) {
                m[c] *= factor_buf[map[c]];
            }
        } else {
            for (std::size_t c = 0; c < n_cells; ++c) {
                const std::uint32_t y = map[c];
                const double f = factor_buf[y];
                if (f >= 0.0) {
                    m[c] *= f;
                } else {
                    m[c] = (m[c] / den_buf[y]) * target[y];
                }
            }
        }
    }
}

double max_margin_error_one(
    const MarginSpec& spec,
    const double* m,
    std::size_t n_cells,
    const double* target,
    double* den_buf) {
    compute_margin_sum(spec, m, n_cells, den_buf);
    double err = 0.0;
    for (std::size_t y = 0; y < spec.size; ++y) {
        const double d = std::abs(den_buf[y] - target[y]);
        if (d > err) {
            err = d;
        }
    }
    return err;
}

void accumulate_sum_alpha(
    const IPFPlan& plan,
    const double* alphas,
    double* sum_alpha) {
    std::fill(sum_alpha, sum_alpha + plan.n_cells, 0.0);
    for (const auto& spec : plan.margins) {
        const double* alpha_i = alphas + spec.alpha_offset;
        if (spec.is_single_sum_axis) {
            const std::size_t outer = spec.outer;
            const std::size_t axis_len = spec.axis_len;
            const std::size_t inner = spec.inner;
            if (inner == 1) {
                for (std::size_t o = 0; o < outer; ++o) {
                    const double a_val = alpha_i[o];
                    double* dst = sum_alpha + o * axis_len;
                    for (std::size_t l = 0; l < axis_len; ++l) {
                        dst[l] += a_val;
                    }
                }
            } else {
                for (std::size_t o = 0; o < outer; ++o) {
                    const double* a_row = alpha_i + o * inner;
                    const std::size_t base = o * axis_len * inner;
                    for (std::size_t l = 0; l < axis_len; ++l) {
                        double* dst = sum_alpha + base + l * inner;
                        for (std::size_t in = 0; in < inner; ++in) {
                            dst[in] += a_row[in];
                        }
                    }
                }
            }
        } else {
            const std::uint32_t* map = spec.cell_to_margin.data();
            for (std::size_t c = 0; c < plan.n_cells; ++c) {
                sum_alpha[c] += alpha_i[map[c]];
            }
        }
    }
}

IPFMetrics solve_with_scratch(
    const IPFPlan& plan,
    const double* counts,
    const double* q_ref,
    const std::uint8_t* mask,
    double tol,
    std::int32_t max_iter,
    double* expected_out,
    double* extrap_out,
    double* alphas_out,
    IPFScratch& sc) {
    const std::size_t n_cells = plan.n_cells;
    const std::size_t n_margins = plan.margins.size();
    const double neg_inf = -std::numeric_limits<double>::infinity();

    double* nn = sc.nn.data();
    double* m = sc.m.data();
    double* m_prev = sc.m_prev.data();
    double* targets = sc.targets.data();
    double* alphas = sc.alphas.data();
    double* den_buf = sc.den_buf.data();
    double* factor_buf = sc.factor_buf.data();
    double* sum_alpha = sc.sum_alpha.data();

    std::fill(alphas, alphas + plan.total_alpha_size, 0.0);

    double total_n = 0.0;
    for (std::size_t c = 0; c < n_cells; ++c) {
        if (mask[c] != 0) {
            nn[c] = counts[c];
            m[c] = q_ref[c];
            total_n += counts[c];
        } else {
            nn[c] = 0.0;
            m[c] = 0.0;
        }
    }

    if (total_n == 0.0) {
        for (std::size_t i = 0; i < n_margins; ++i) {
            const auto& spec = plan.margins[i];
            double* alpha_i = alphas + spec.alpha_offset;
            compute_margin_sum(spec, m, n_cells, den_buf);
            for (std::size_t y = 0; y < spec.size; ++y) {
                if (den_buf[y] > 0.0) {
                    alpha_i[y] = neg_inf;
                }
            }
            if (spec.is_single_sum_axis) {
                for (std::size_t o = 0; o < spec.outer; ++o) {
                    const std::size_t base = o * spec.axis_len * spec.inner;
                    for (std::size_t l = 0; l < spec.axis_len; ++l) {
                        double* dst = m + base + l * spec.inner;
                        for (std::size_t in = 0; in < spec.inner; ++in) {
                            if (den_buf[o * spec.inner + in] > 0.0) {
                                dst[in] = 0.0;
                            }
                        }
                    }
                }
            } else {
                const std::uint32_t* map = spec.cell_to_margin.data();
                for (std::size_t c = 0; c < n_cells; ++c) {
                    if (den_buf[map[c]] > 0.0) {
                        m[c] = 0.0;
                    }
                }
            }
        }
        std::fill(expected_out, expected_out + n_cells, 0.0);
        accumulate_sum_alpha(plan, alphas, sum_alpha);
        for (std::size_t c = 0; c < n_cells; ++c) {
            extrap_out[c] = (q_ref[c] > 0.0) ? (q_ref[c] * std::exp(sum_alpha[c])) : 0.0;
        }
        if (alphas_out != nullptr) {
            std::copy(alphas, alphas + plan.total_alpha_size, alphas_out);
        }
        return IPFMetrics{true, 0, 0.0, 0.0};
    }

    for (std::size_t i = 0; i < n_margins; ++i) {
        const auto& spec = plan.margins[i];
        compute_margin_sum(spec, nn, n_cells, targets + spec.alpha_offset);
    }

    const double margin_tol = tol * std::max(1.0, total_n / plan.mean_margin_size);
    const double cell_floor = std::max(tol * total_n / static_cast<double>(n_cells), 1e-300);

    bool converged = false;
    std::int32_t n_iter = 0;
    double max_margin_err = std::numeric_limits<double>::infinity();
    double max_rel_change = std::numeric_limits<double>::infinity();

    for (std::int32_t it = 1; it <= max_iter; ++it) {
        n_iter = it;
        std::copy(m, m + n_cells, m_prev);

        for (std::size_t i = 0; i < n_margins; ++i) {
            const auto& spec = plan.margins[i];
            ipf_update_margin(
                spec,
                n_cells,
                targets + spec.alpha_offset,
                m,
                alphas + spec.alpha_offset,
                den_buf,
                factor_buf);
        }

        max_margin_err = 0.0;
        for (std::size_t i = 0; i < n_margins; ++i) {
            const auto& spec = plan.margins[i];
            const double err_i = max_margin_error_one(
                spec, m, n_cells, targets + spec.alpha_offset, den_buf);
            if (err_i > max_margin_err) {
                max_margin_err = err_i;
            }
        }

        max_rel_change = 0.0;
        for (std::size_t c = 0; c < n_cells; ++c) {
            const double denom = std::max(m_prev[c], cell_floor);
            const double rel = std::abs(m[c] - m_prev[c]) / denom;
            if (rel > max_rel_change) {
                max_rel_change = rel;
            }
        }

        if (max_margin_err <= margin_tol && max_rel_change <= tol) {
            converged = true;
            break;
        }
    }

    std::copy(m, m + n_cells, expected_out);
    accumulate_sum_alpha(plan, alphas, sum_alpha);
    for (std::size_t c = 0; c < n_cells; ++c) {
        extrap_out[c] = (q_ref[c] > 0.0) ? (q_ref[c] * std::exp(sum_alpha[c])) : 0.0;
    }
    if (alphas_out != nullptr) {
        std::copy(alphas, alphas + plan.total_alpha_size, alphas_out);
    }

    return IPFMetrics{converged, n_iter, max_margin_err, max_rel_change};
}

}  // namespace

IPFPlan build_ipf_plan(
    const std::vector<std::size_t>& shape,
    const std::vector<std::vector<std::size_t>>& margins) {
    if (shape.empty()) {
        throw std::invalid_argument("shape must be non-empty");
    }
    if (margins.empty()) {
        throw std::invalid_argument("margins must be non-empty");
    }

    const std::size_t ndim = shape.size();
    std::size_t n_cells = 1;
    for (std::size_t s : shape) {
        if (s == 0) {
            throw std::invalid_argument("shape dimensions must be > 0");
        }
        n_cells *= s;
    }

    // C-order strides
    std::vector<std::size_t> strides(ndim, 1);
    for (std::size_t d = ndim; d-- > 1;) {
        strides[d - 1] = strides[d] * shape[d];
    }

    IPFPlan plan;
    plan.shape = shape;
    plan.n_cells = n_cells;
    plan.margins.reserve(margins.size());

    std::size_t alpha_offset = 0;
    double sum_margin_sizes = 0.0;

    for (const auto& kept_raw : margins) {
        std::vector<bool> is_kept(ndim, false);
        std::vector<std::size_t> kept;
        kept.reserve(kept_raw.size());
        for (std::size_t ax : kept_raw) {
            if (ax >= ndim) {
                throw std::invalid_argument("margin axis out of range");
            }
            if (is_kept[ax]) {
                throw std::invalid_argument("duplicate axis in margin");
            }
            is_kept[ax] = true;
            kept.push_back(ax);
        }
        std::sort(kept.begin(), kept.end());

        std::vector<std::size_t> summed;
        for (std::size_t ax = 0; ax < ndim; ++ax) {
            if (!is_kept[ax]) {
                summed.push_back(ax);
            }
        }

        MarginSpec spec;
        spec.alpha_offset = alpha_offset;
        std::size_t m_size = 1;
        for (std::size_t ax : kept) {
            m_size *= shape[ax];
        }
        spec.size = m_size;

        if (summed.size() == 1) {
            const std::size_t sum_ax = summed[0];
            spec.is_single_sum_axis = true;
            spec.axis_len = shape[sum_ax];
            std::size_t outer = 1;
            for (std::size_t ax = 0; ax < sum_ax; ++ax) {
                outer *= shape[ax];
            }
            std::size_t inner = 1;
            for (std::size_t ax = sum_ax + 1; ax < ndim; ++ax) {
                inner *= shape[ax];
            }
            spec.outer = outer;
            spec.inner = inner;
            if (inner > plan.max_inner) {
                plan.max_inner = inner;
            }
        } else {
            spec.is_single_sum_axis = false;
            spec.cell_to_margin.resize(n_cells);
            // Precompute margin strides in sorted kept-axis order
            std::vector<std::size_t> m_strides(kept.size(), 1);
            for (std::size_t k = kept.size(); k-- > 1;) {
                m_strides[k - 1] = m_strides[k] * shape[kept[k]];
            }
            for (std::size_t c = 0; c < n_cells; ++c) {
                std::size_t y = 0;
                for (std::size_t k = 0; k < kept.size(); ++k) {
                    const std::size_t ax = kept[k];
                    const std::size_t coord = (c / strides[ax]) % shape[ax];
                    y += coord * m_strides[k];
                }
                spec.cell_to_margin[c] = static_cast<std::uint32_t>(y);
            }
        }

        alpha_offset += m_size;
        sum_margin_sizes += static_cast<double>(m_size);
        if (m_size > plan.max_margin_size) {
            plan.max_margin_size = m_size;
        }
        plan.margins.push_back(std::move(spec));
    }

    plan.total_alpha_size = alpha_offset;
    plan.mean_margin_size = sum_margin_sizes / static_cast<double>(plan.margins.size());
    return plan;
}

IPFMetrics ipf_solve_single(
    const IPFPlan& plan,
    const double* counts,
    const double* q_ref,
    const std::uint8_t* mask,
    double tol,
    std::int32_t max_iter,
    double* expected_out,
    double* extrap_out,
    double* alphas_out) {
    if (!(tol > 0.0) || !std::isfinite(tol)) {
        throw std::invalid_argument("tol must be positive and finite");
    }
    if (max_iter < 1) {
        throw std::invalid_argument("max_iter must be >= 1");
    }
    IPFScratch sc(plan);
    return solve_with_scratch(
        plan, counts, q_ref, mask, tol, max_iter, expected_out, extrap_out, alphas_out, sc);
}

void ipf_solve_batch(
    const IPFPlan& plan,
    std::size_t batch_size,
    const double* counts_batch,
    const double* q_refs_batch,
    std::size_t q_ref_batch_size,
    const std::uint8_t* masks_batch,
    std::size_t mask_batch_size,
    double tol,
    std::int32_t max_iter,
    double* expected_out,
    double* extrap_out,
    std::uint8_t* converged_out,
    std::int32_t* n_iter_out) {
    if (!(tol > 0.0) || !std::isfinite(tol)) {
        throw std::invalid_argument("tol must be positive and finite");
    }
    if (max_iter < 1) {
        throw std::invalid_argument("max_iter must be >= 1");
    }
    if (batch_size == 0) {
        return;
    }
    if (q_ref_batch_size != 1 && q_ref_batch_size != batch_size) {
        throw std::invalid_argument("q_ref_batch_size must be 1 or batch_size");
    }
    if (mask_batch_size != 1 && mask_batch_size != batch_size) {
        throw std::invalid_argument("mask_batch_size must be 1 or batch_size");
    }

    const std::size_t n_cells = plan.n_cells;
    const bool q_bcast = (q_ref_batch_size == 1);
    const bool m_bcast = (mask_batch_size == 1);

#ifdef _OPENMP
#pragma omp parallel if (batch_size >= 4)
#endif
    {
        IPFScratch sc(plan);
#ifdef _OPENMP
#pragma omp for schedule(guided)
#endif
        for (std::size_t b = 0; b < batch_size; ++b) {
            const double* counts_b = counts_batch + b * n_cells;
            const double* q_b = q_bcast ? q_refs_batch : (q_refs_batch + b * n_cells);
            const std::uint8_t* mask_b = m_bcast ? masks_batch : (masks_batch + b * n_cells);
            double* exp_b = expected_out + b * n_cells;
            double* extrap_b = extrap_out + b * n_cells;

            const IPFMetrics met = solve_with_scratch(
                plan, counts_b, q_b, mask_b, tol, max_iter, exp_b, extrap_b, nullptr, sc);
            converged_out[b] = met.converged ? std::uint8_t{1} : std::uint8_t{0};
            n_iter_out[b] = met.n_iter;
        }
    }
}

}  // namespace damask
