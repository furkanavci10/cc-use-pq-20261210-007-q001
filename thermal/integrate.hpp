#pragma once
#include "evidence/exposure.hpp"

namespace thermal {
struct Run {
    std::size_t completed = 0;
    std::size_t steps = 0;
    Field field;
    std::vector<StageEvidence> history;
};

class Integrator {
public:
    explicit Integrator(const Config& config);
    Run begin() const;
    void advance(Run& run, std::size_t target) const;
    void validate_run(const Run& run) const;
private:
    const Config& config_;
    HeatOperator op_;
    StageEvidence run_stage(Field& field, std::size_t ordinal, std::size_t budget_remaining) const;
};
}  // namespace thermal
