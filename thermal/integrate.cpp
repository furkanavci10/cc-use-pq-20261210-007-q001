#include "thermal/integrate.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace thermal {
namespace {
bool close(double a, double b) {
    return std::abs(a - b) <= 1e-9 * std::max({1.0, std::abs(a), std::abs(b)});
}

// One constant-contact-schedule piece inside a stage. window_of_range[r] is
// the flat Config::contact_windows index active for contact range r.
struct ScheduleSegment {
    double from = 0, to = 0;
    std::vector<std::size_t> window_of_range;
};

std::vector<ScheduleSegment> build_segments(const Config& config, double from, double to) {
    std::set<double> cuts{from, to};
    for (const auto& window : config.contact_windows) {
        if (window.t0 > from && window.t0 < to) cuts.insert(window.t0);
        if (window.t1 > from && window.t1 < to) cuts.insert(window.t1);
    }
    std::vector<double> boundaries(cuts.begin(), cuts.end());
    std::vector<ScheduleSegment> segments;
    for (std::size_t i = 0; i + 1 < boundaries.size(); ++i) {
        const double lo = boundaries[i];
        const double hi = boundaries[i + 1];
        if (!(hi > lo)) throw std::runtime_error("contact schedule produced a zero-length segment");
        ScheduleSegment segment;
        segment.from = lo;
        segment.to = hi;
        segment.window_of_range.assign(config.contacts.size(), 0);
        for (std::size_t r = 0; r < config.contacts.size(); ++r) {
            std::size_t best = 0;
            bool found = false;
            for (std::size_t w = 0; w < config.contact_windows.size(); ++w) {
                const auto& window = config.contact_windows[w];
                if (window.range != r || window.t0 > lo) continue;
                if (!found || window.t0 > config.contact_windows[best].t0) {
                    best = w;
                    found = true;
                }
            }
            if (!found) throw std::runtime_error("contact range has no effective window at segment time");
            segment.window_of_range[r] = best;
        }
        segments.push_back(std::move(segment));
    }
    if (segments.empty()) throw std::runtime_error("contact schedule covers no time");
    return segments;
}

class Stepper {
public:
    Stepper(const HeatOperator& op, std::size_t count, std::size_t ranges)
        : op_(op), u1_(count), u2_(count), slope_(count), next_(count),
          contact_a_(ranges), contact_b_(ranges), contact_c_(ranges) {}

    void step(Field& field, double dt, const BoundaryOperator& rhs, HeatRates& integrated,
        const std::vector<std::size_t>* row_of_range, std::vector<ContactRow>* rows) {
        std::vector<double>* rates_a = contact_a_.empty() ? nullptr : &contact_a_;
        const auto a = op_.evaluate(rhs, field, slope_, rates_a);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u1_[i] = field[i] + dt * slope_[i];
        }
        std::vector<double>* rates_b = contact_b_.empty() ? nullptr : &contact_b_;
        const auto b = op_.evaluate(rhs, u1_, slope_, rates_b);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        std::vector<double>* rates_c = contact_c_.empty() ? nullptr : &contact_c_;
        const auto c = op_.evaluate(rhs, u2_, slope_, rates_c);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("temperature advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        if (row_of_range != nullptr && rows != nullptr && !contact_a_.empty()) {
            for (std::size_t r = 0; r < contact_a_.size(); ++r) {
                const double net = dt * (contact_a_[r] + contact_b_[r] + 4.0 * contact_c_[r]) / 6.0;
                ContactRow& row = (*rows)[(*row_of_range)[r]];
                row.energy_a += net;
                row.energy_b += -net;
                row.gross_b_to_a += dt * (std::max(contact_a_[r], 0.0) + std::max(contact_b_[r], 0.0) +
                    4.0 * std::max(contact_c_[r], 0.0)) / 6.0;
                row.gross_a_to_b += dt * (std::max(-contact_a_[r], 0.0) + std::max(-contact_b_[r], 0.0) +
                    4.0 * std::max(-contact_c_[r], 0.0)) / 6.0;
            }
        }
        field.swap(next_);
    }
    const Field& prior() const { return next_; }
private:
    const HeatOperator& op_;
    Field u1_, u2_, slope_, next_;
    std::vector<double> contact_a_, contact_b_, contact_c_;
};
}

Integrator::Integrator(const Config& config) : config_(config), op_(config) {}

Run Integrator::begin() const { return {0, 0, op_.initial(), {}}; }

StageEvidence Integrator::run_stage(Field& field, std::size_t ordinal,
    std::size_t budget_remaining) const {
    const auto& stage = config_.stages[ordinal];
    StageEvidence ledger;
    ledger.ordinal = ordinal;
    ledger.from = config_.start(ordinal);
    ledger.to = stage.end;
    ledger.energy_start = op_.energy(field);
    ledger.smallest_step = std::numeric_limits<double>::infinity();
    std::vector<std::size_t> indices;
    for (const auto& probe : config_.probes) {
        const auto index = config_.cell(probe.x, probe.y);
        indices.push_back(index);
        ledger.probes.push_back(initial_exposure(field[index], probe.threshold, ledger.from));
    }
    Stepper method(op_, field.size(), config_.contacts.size());
    const auto segments = build_segments(config_, ledger.from, ledger.to);
    std::size_t stage_steps = 0;
    double time = ledger.from;
    for (const auto& segment : segments) {
        const auto rhs = op_.prepare(stage, segment.window_of_range);
        const double duration = segment.to - segment.from;
        const double bound = std::min(config_.max_step, rhs.stable_step);
        const double needed = std::ceil(duration / bound);
        if (!std::isfinite(needed) || needed < 1 ||
            static_cast<std::size_t>(needed) > budget_remaining - stage_steps) {
            throw std::runtime_error("step budget would be exceeded in stage: " + stage.name);
        }
        const std::size_t count = static_cast<std::size_t>(needed);
        stage_steps += count;
        std::vector<std::size_t> row_of_range(config_.contacts.size());
        for (std::size_t r = 0; r < config_.contacts.size(); ++r) {
            const auto& window = config_.contact_windows[segment.window_of_range[r]];
            ContactRow row;
            row.range = r;
            row.window = segment.window_of_range[r];
            row.kind = window.kind;
            row.t0 = window.t0;
            row.t1 = window.t1;
            row.rc = window.rc;
            row.pressure = window.pressure;
            row.basis = window.basis;
            ledger.contacts.push_back(std::move(row));
            row_of_range[r] = ledger.contacts.size() - 1;
        }
        const double nominal = duration / static_cast<double>(count);
        double segment_time = segment.from;
        for (std::size_t i = 1; i <= count; ++i) {
            const double next = i == count ? segment.to : segment.from + nominal * static_cast<double>(i);
            const double dt = next - segment_time;
            if (dt <= 0 || dt > rhs.stable_step * (1 + 1e-9)) {
                throw std::runtime_error("time step cannot be represented safely");
            }
            ledger.smallest_step = std::min(ledger.smallest_step, dt);
            ledger.largest_step = std::max(ledger.largest_step, dt);
            method.step(field, dt, rhs, ledger.integrated,
                config_.contacts.empty() ? nullptr : &row_of_range, &ledger.contacts);
            for (std::size_t j = 0; j < indices.size(); ++j) {
                const auto index = indices[j];
                observe(ledger.probes[j], method.prior()[index], field[index],
                    config_.probes[j].threshold, time, next);
            }
            time = next;
            segment_time = next;
        }
    }
    ledger.steps = stage_steps;
    for (const auto index : indices) ledger.probe_final.push_back(field[index]);
    ledger.energy_end = op_.energy(field);
    validate_stage_evidence(config_, ledger, ordinal);
    const double scale = std::max({1.0, std::abs(ledger.energy_start), std::abs(ledger.energy_end),
        std::abs(ledger.integrated.total())});
    if (std::abs(balance_residual(ledger)) > 1e-8 * scale) {
        throw std::runtime_error("discrete energy balance outside tolerance");
    }
    return ledger;
}

void Integrator::advance(Run& run, std::size_t target) const {
    validate_run(run);
    if (target < run.completed || target > config_.stages.size()) {
        throw std::runtime_error("target is outside the remaining handoff stages");
    }
    while (run.completed < target) {
        Field candidate = run.field;
        auto evidence = run_stage(candidate, run.completed, config_.step_budget - run.steps);
        run.history.push_back(std::move(evidence));
        run.field.swap(candidate);
        ++run.completed;
        run.steps += run.history.back().steps;
    }
}

void Integrator::validate_run(const Run& run) const {
    if (run.completed > config_.stages.size() || run.completed != run.history.size() ||
        run.field.size() != op_.initial().size() || run.steps > config_.step_budget) {
        throw std::runtime_error("invalid checkpoint dimensions or progress");
    }
    if (!std::all_of(run.field.begin(), run.field.end(), [](double t) {
        return std::isfinite(t) && std::abs(t) <= 1e16;
    })) throw std::runtime_error("checkpoint contains invalid temperature");
    std::size_t steps = 0;
    double energy = op_.energy(op_.initial());
    for (std::size_t i = 0; i < run.completed; ++i) {
        const auto& stage = run.history[i];
        validate_stage_evidence(config_, stage, i);
        if (!close(stage.energy_start, energy) || stage.steps > config_.step_budget - steps) {
            throw std::runtime_error("checkpoint history has a gap");
        }
        steps += stage.steps;
        energy = stage.energy_end;
    }
    if (steps != run.steps || !close(energy, op_.energy(run.field))) {
        throw std::runtime_error("checkpoint field conflicts with energy ledger");
    }
    for (std::size_t i = 0; i < config_.probes.size(); ++i) {
        const auto& p = config_.probes[i];
        const auto index = config_.cell(p.x, p.y);
        const double expected = run.completed ? run.history.back().probe_final[i] : op_.initial()[index];
        if (expected != run.field[index]) throw std::runtime_error("checkpoint conflicts with probe ledger");
    }
    if (!run.completed && run.field != op_.initial()) throw std::runtime_error("initial field mismatch");
}
}  // namespace thermal
