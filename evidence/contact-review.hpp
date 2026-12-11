#pragma once
#include "thermal/integrate.hpp"
#include <string>
#include <vector>

namespace thermal {

struct ContactAuditRow {
    std::size_t stage = 0;
    std::size_t range = 0;
    std::size_t window = 0;
    ContactKind kind = ContactKind::missing;
    double t0 = 0, t1 = 0;
    double rc = 0, pressure = 0;
    std::string basis;
    double energy_a = 0, energy_b = 0;
    double residual = 0;
    double gross_a_to_b = 0, gross_b_to_a = 0;
};

struct ProbeConfirmation {
    std::string probe;
    // confirmed: the probe sits in a scope whose contact conditions are all
    // proven (or no unresolved seam reaches it). gap: its scope contains a
    // missing-evidence window.
    std::string status = "confirmed";
    std::string specimen;
    double excess = 0;
};

struct SpecimenVerdict {
    std::string name;
    std::size_t x0 = 0, x1 = 0, y0 = 0, y1 = 0;
    std::vector<std::string> probes;
    std::vector<std::string> ranges;
    bool evidence_complete = true;
    std::string handoff = "ready";  // ready | hold-evidence
};

struct ContactAudit {
    std::vector<ContactAuditRow> rows;
    double max_residual = 0;
    std::size_t missing_rows = 0;
    std::vector<ProbeConfirmation> confirmations;
    std::vector<SpecimenVerdict> specimens;
    bool balanced = true;
};

// Flatten the stage ledgers, enforce the 1e-8 J/m two-sided cancellation,
// and scope probe confirmation and specimen handoff verdicts.
ContactAudit audit_contacts(const Config& config, const Run& run);
std::string format_contact_audit(const ContactAudit& audit, const Config& config);

// Analytic discrete steady-state reference for a one-dimensional flat plate
// with exactly one full-height vertical contact range carrying a known rc and
// fixed west/east temperatures. The network mirrors the FVM half-cell
// resistances and the series contact resistance.
struct PlateNetwork {
    double resistance = 0;       // total areal resistance m^2 K/W
    double flux_density = 0;      // signed W/m^2, west -> east positive
    std::vector<double> center_temperature;
};
PlateNetwork build_plate_network(const Config& config);

struct PlateCheck {
    bool applicable = true;
    bool pass = false;
    double temperature_error = 0;
    double flux_density_error = 0;
    double energy_error = 0;
    double cancellation = 0;
    double expected_flux_density = 0;
    double actual_flux_density = 0;
    double expected_energy_a = 0;
    double actual_energy_a = 0;
    std::string note;
};
PlateCheck check_plate_reference(const Config& config);
std::string format_plate_check(const PlateCheck& check, const Config& config);

}  // namespace thermal
