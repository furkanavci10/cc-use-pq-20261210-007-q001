#pragma once
#include "model/config.hpp"
#include "thermal/operator.hpp"
#include <cstdint>
#include <vector>

namespace thermal {
struct Exposure {
    double minimum, maximum;
    double above;
    double excess;
    double first_onset;
    double last_above_end;
    std::uint64_t episodes;
    bool active;
};

// One two-sided contact energy ledger row for a single effective time window
// during one stage. Side A is the lower-cut cell side (west for a vertical
// seam, south for a horizontal seam); q is the discrete flux rate entering A
// and both side energies are integrated with the same SSPRK heat weights.
struct ContactRow {
    std::size_t range = 0;
    std::size_t window = 0;
    ContactKind kind = ContactKind::missing;
    double t0 = 0, t1 = 0;
    double rc = 0;
    double pressure = 0;
    std::string basis;
    double energy_a = 0;       // net J/m entering side A
    double energy_b = 0;       // net J/m entering side B (opposite bookkeeping)
    double gross_a_to_b = 0;   // gross J/m flowing A -> B
    double gross_b_to_a = 0;   // gross J/m flowing B -> A
};

struct StageEvidence {
    std::size_t ordinal = 0;
    std::size_t steps = 0;
    double from = 0, to = 0;
    double energy_start = 0, energy_end = 0;
    HeatRates integrated;
    std::vector<Exposure> probes;
    std::vector<double> probe_final;
    std::vector<ContactRow> contacts;
    double smallest_step = 0;
    double largest_step = 0;
};

Exposure initial_exposure(double temp, double threshold, double at);
void observe(Exposure& evidence, double previous, double next, double threshold, double from, double to);
void integrate_heat(HeatRates& integrated, const HeatRates& first, const HeatRates& second,
    const HeatRates& third, double dt);
double balance_residual(const StageEvidence& stage);
Exposure combined_exposure(const Config& config, const std::vector<StageEvidence>& stages, std::size_t probe);
bool exceeds(const Exposure& exposure, const Probe& probe);
void validate_stage_evidence(const Config& config, const StageEvidence& stage, std::size_t expected);
}
