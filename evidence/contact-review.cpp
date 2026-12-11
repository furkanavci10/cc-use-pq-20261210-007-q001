#include "evidence/contact-review.hpp"
#include <algorithm>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace thermal {
namespace {
bool contains(const Specimen& specimen, std::size_t x, std::size_t y) {
    return specimen.x0 <= x && x < specimen.x1 && specimen.y0 <= y && y < specimen.y1;
}

bool range_in_specimen(const ContactRange& range, const Specimen& specimen) {
    if (range.vertical) {
        return specimen.x0 <= range.cut && range.cut <= specimen.x1 &&
            specimen.y0 <= range.along0 && range.along1 <= specimen.y1;
    }
    return specimen.y0 <= range.cut && range.cut <= specimen.y1 &&
        specimen.x0 <= range.along0 && range.along1 <= specimen.x1;
}

std::vector<std::size_t> column_materials(const Config& config) {
    std::vector<std::size_t> material_of_cell(config.nx * config.ny);
    for (const auto& block : config.blocks) {
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                material_of_cell[config.cell(x, y)] = block.material;
            }
        }
    }
    std::vector<std::size_t> column(config.nx, 0);
    for (std::size_t x = 0; x < config.nx; ++x) {
        column[x] = material_of_cell[config.cell(x, 0)];
        for (std::size_t y = 1; y < config.ny; ++y) {
            if (material_of_cell[config.cell(x, y)] != column[x]) {
                throw std::runtime_error("plate reference requires one material per grid column");
            }
        }
    }
    return column;
}
}  // namespace

ContactAudit audit_contacts(const Config& config, const Run& run) {
    Integrator(config).validate_run(run);
    ContactAudit audit;
    for (std::size_t stage = 0; stage < run.history.size(); ++stage) {
        for (const auto& row : run.history[stage].contacts) {
            ContactAuditRow item;
            item.stage = stage;
            item.range = row.range;
            item.window = row.window;
            item.kind = row.kind;
            item.t0 = row.t0;
            item.t1 = row.t1;
            item.rc = row.rc;
            item.pressure = row.pressure;
            item.basis = row.basis;
            item.energy_a = row.energy_a;
            item.energy_b = row.energy_b;
            item.residual = row.energy_a + row.energy_b;
            item.gross_a_to_b = row.gross_a_to_b;
            item.gross_b_to_a = row.gross_b_to_a;
            audit.max_residual = std::max(audit.max_residual, std::abs(item.residual));
            if (row.kind == ContactKind::missing) ++audit.missing_rows;
            audit.rows.push_back(std::move(item));
        }
    }
    audit.balanced = audit.max_residual <= contact_cancel_tolerance;

    for (const auto& specimen : config.specimens) {
        SpecimenVerdict verdict;
        verdict.name = specimen.name;
        verdict.x0 = specimen.x0;
        verdict.x1 = specimen.x1;
        verdict.y0 = specimen.y0;
        verdict.y1 = specimen.y1;
        for (const auto& probe : config.probes) {
            if (contains(specimen, probe.x, probe.y)) verdict.probes.push_back(probe.name);
        }
        verdict.evidence_complete = true;
        for (std::size_t r = 0; r < config.contacts.size(); ++r) {
            if (!range_in_specimen(config.contacts[r], specimen)) continue;
            verdict.ranges.push_back(config.contacts[r].name);
            for (const auto& window : config.contact_windows) {
                if (window.range == r && window.kind == ContactKind::missing) {
                    verdict.evidence_complete = false;
                }
            }
        }
        verdict.handoff = verdict.evidence_complete ? "ready" : "hold-evidence";
        audit.specimens.push_back(std::move(verdict));
    }

    // Graph fallback for probes not covered by an explicit specimen scope:
    // remove every face of a range that has any missing window and test
    // whether the probe's confirmed-network component reaches a gap endpoint.
    std::unordered_set<std::size_t> removed_edges;
    std::vector<char> gap_endpoint(config.nx * config.ny, 0);
    for (std::size_t r = 0; r < config.contacts.size(); ++r) {
        bool unresolved = false;
        for (const auto& window : config.contact_windows) {
            if (window.range == r && window.kind == ContactKind::missing) unresolved = true;
        }
        if (!unresolved) continue;
        const auto& range = config.contacts[r];
        if (range.vertical) {
            for (std::size_t y = range.along0; y < range.along1; ++y) {
                const std::size_t a = config.cell(range.cut - 1, y);
                const std::size_t b = config.cell(range.cut, y);
                removed_edges.insert(2 * a + 0);
                gap_endpoint[a] = gap_endpoint[b] = 1;
            }
        } else {
            for (std::size_t x = range.along0; x < range.along1; ++x) {
                const std::size_t a = config.cell(x, range.cut - 1);
                const std::size_t b = config.cell(x, range.cut);
                removed_edges.insert(2 * a + 1);
                gap_endpoint[a] = gap_endpoint[b] = 1;
            }
        }
    }
    std::vector<char> reached(config.nx * config.ny, 0);
    auto component_reaches_gap = [&](std::size_t start) {
        if (removed_edges.empty()) return false;
        std::fill(reached.begin(), reached.end(), 0);
        std::vector<std::size_t> stack{start};
        reached[start] = 1;
        while (!stack.empty()) {
            const std::size_t cell = stack.back();
            stack.pop_back();
            if (gap_endpoint[cell]) return true;
            const std::size_t x = cell % config.nx;
            const std::size_t y = cell / config.nx;
            auto visit = [&](std::size_t next, std::size_t edge_key) {
                if (reached[next] || removed_edges.count(edge_key)) return;
                reached[next] = 1;
                stack.push_back(next);
            };
            if (x + 1 < config.nx) visit(cell + 1, 2 * cell + 0);
            if (x > 0) visit(cell - 1, 2 * (cell - 1) + 0);
            if (y + 1 < config.ny) visit(cell + config.nx, 2 * cell + 1);
            if (y > 0) visit(cell - config.nx, 2 * (cell - config.nx) + 1);
        }
        return false;
    };

    for (std::size_t i = 0; i < config.probes.size(); ++i) {
        const auto& probe = config.probes[i];
        ProbeConfirmation confirmation;
        confirmation.probe = probe.name;
        const auto exposure = combined_exposure(config, run.history, i);
        confirmation.excess = exposure.excess;
        bool in_gap_specimen = false;
        std::string ready_specimen;
        for (const auto& verdict : audit.specimens) {
            bool contained = false;
            for (const auto& name : verdict.probes) {
                if (name == probe.name) contained = true;
            }
            if (!contained) continue;
            if (!verdict.evidence_complete) {
                in_gap_specimen = true;
                confirmation.specimen = verdict.name;
            } else if (ready_specimen.empty()) {
                ready_specimen = verdict.name;
            }
        }
        if (in_gap_specimen) {
            confirmation.status = "gap";
        } else if (!ready_specimen.empty()) {
            confirmation.status = "confirmed";
            confirmation.specimen = ready_specimen;
        } else {
            confirmation.status = component_reaches_gap(config.cell(probe.x, probe.y)) ? "gap" : "confirmed";
        }
        audit.confirmations.push_back(std::move(confirmation));
    }
    return audit;
}

std::string format_contact_audit(const ContactAudit& audit, const Config& config) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "contact-audit scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    out << "contact-balance rows " << audit.rows.size() << " missing-rows " << audit.missing_rows
        << " max-cancel-residual " << audit.max_residual
        << " tolerance " << contact_cancel_tolerance << ' ' << (audit.balanced ? "balanced" : "UNBALANCED") << '\n';
    for (const auto& row : audit.rows) {
        const auto& range = config.contacts.at(row.range);
        out << "contact-row stage " << row.stage << ' ' << range.name << ' ' << row.window << ' '
            << contact_kind_name(row.kind) << ' ' << row.t0 << ' ' << row.t1 << ' ' << row.rc << ' '
            << row.pressure << ' ' << row.basis
            << " energy-a " << row.energy_a << " energy-b " << row.energy_b
            << " residual " << row.residual << " gross-a-to-b " << row.gross_a_to_b
            << " gross-b-to-a " << row.gross_b_to_a << '\n';
    }
    for (const auto& verdict : audit.specimens) {
        out << "specimen " << verdict.name << ' ' << verdict.x0 << ' ' << verdict.x1 << ' '
            << verdict.y0 << ' ' << verdict.y1 << ' '
            << (verdict.evidence_complete ? "evidence-complete" : "evidence-gap") << ' '
            << verdict.handoff << " probes";
        for (const auto& name : verdict.probes) out << ' ' << name;
        out << " ranges";
        for (const auto& name : verdict.ranges) out << ' ' << name;
        out << '\n';
    }
    for (const auto& confirmation : audit.confirmations) {
        out << "confirmed-probe " << confirmation.probe << ' ' << confirmation.status
            << " specimen " << (confirmation.specimen.empty() ? "-" : confirmation.specimen)
            << " confirmed-excess " << confirmation.excess << '\n';
    }
    return out.str();
}

PlateNetwork build_plate_network(const Config& config) {
    if (config.contacts.size() != 1) throw std::runtime_error("plate reference needs exactly one contact range");
    const auto& range = config.contacts.front();
    if (!range.vertical || range.along0 != 0 || range.along1 != config.ny) {
        throw std::runtime_error("plate reference needs one full-height vertical contact range");
    }
    if (config.stages.size() != 1 || config.stages.front().generation != 0) {
        throw std::runtime_error("plate reference needs one source-free stage");
    }
    const auto& stage = config.stages.front();
    if (stage.sides[static_cast<std::size_t>(Face::west)].kind != BoundaryKind::fixed ||
        stage.sides[static_cast<std::size_t>(Face::east)].kind != BoundaryKind::fixed ||
        stage.sides[static_cast<std::size_t>(Face::south)].kind != BoundaryKind::insulated ||
        stage.sides[static_cast<std::size_t>(Face::north)].kind != BoundaryKind::insulated) {
        throw std::runtime_error("plate reference needs fixed west/east and insulated south/north");
    }
    std::size_t window_count = 0;
    double rc = 0;
    for (const auto& window : config.contact_windows) {
        if (window.range != 0) continue;
        ++window_count;
        if (window.kind == ContactKind::missing || !(window.rc > 0)) {
            throw std::runtime_error("plate reference contact needs a proven known resistance");
        }
        rc = window.rc;
    }
    if (window_count != 1) throw std::runtime_error("plate reference needs exactly one contact window");
    const auto column = column_materials(config);
    const double dx = config.dx();
    std::vector<double> k(config.nx);
    for (std::size_t x = 0; x < config.nx; ++x) k[x] = config.materials[column[x]].kx;

    PlateNetwork network;
    network.center_temperature.resize(config.nx);
    double cumulative = 0.5 * dx / k[0];  // fixed west face to column 0 center
    network.center_temperature[0] = cumulative;
    for (std::size_t i = 0; i + 1 < config.nx; ++i) {
        double link_resistance = 0.5 * dx / k[i] + 0.5 * dx / k[i + 1];
        if (range.cut == i + 1) link_resistance += rc;
        cumulative += link_resistance;
        network.center_temperature[i + 1] = cumulative;
    }
    cumulative += 0.5 * dx / k[config.nx - 1];  // last center to fixed east face
    network.resistance = cumulative;
    const double west_temperature = stage.sides[static_cast<std::size_t>(Face::west)].ambient;
    const double east_temperature = stage.sides[static_cast<std::size_t>(Face::east)].ambient;
    network.flux_density = (west_temperature - east_temperature) / network.resistance;
    for (std::size_t i = 0; i < config.nx; ++i) {
        network.center_temperature[i] = west_temperature - network.flux_density * network.center_temperature[i];
    }
    return network;
}

PlateCheck check_plate_reference(const Config& config) {
    PlateCheck check;
    try {
        const auto network = build_plate_network(config);
        Integrator solver(config);
        auto run = solver.begin();
        solver.advance(run, config.stages.size());
        double temperature_error = 0;
        for (std::size_t y = 0; y < config.ny; ++y) {
            for (std::size_t x = 0; x < config.nx; ++x) {
                temperature_error = std::max(temperature_error,
                    std::abs(run.field[config.cell(x, y)] - network.center_temperature[x]));
            }
        }
        const auto& stage = config.stages.front();
        const double duration = stage.end - config.start(0);
        const double expected_energy_a = -network.flux_density * config.height * duration;
        const auto& rows = run.history.front().contacts;
        const ContactRow* row = nullptr;
        for (const auto& candidate : rows) {
            if (candidate.range == 0) row = &candidate;
        }
        if (row == nullptr) throw std::runtime_error("plate run produced no contact ledger row");
        check.temperature_error = temperature_error;
        check.expected_flux_density = network.flux_density;
        check.expected_energy_a = expected_energy_a;
        check.actual_energy_a = row->energy_a;
        check.actual_flux_density = -row->energy_a / (config.height * duration);
        check.flux_density_error = std::abs(check.actual_flux_density - network.flux_density);
        check.energy_error = std::abs(row->energy_a - expected_energy_a);
        check.cancellation = std::abs(row->energy_a + row->energy_b);
        check.pass = temperature_error <= 1e-7 &&
            check.flux_density_error <= 1e-7 * std::max(1.0, std::abs(network.flux_density)) &&
            check.energy_error <= 1e-6 * std::max(1.0, std::abs(expected_energy_a)) &&
            check.cancellation <= contact_cancel_tolerance;
        check.note = check.pass ? "plate reference matches analytic series solution"
                                : "plate reference mismatch beyond tolerance";
    } catch (const std::exception& error) {
        check.applicable = false;
        check.pass = false;
        check.note = error.what();
    }
    return check;
}

std::string format_plate_check(const PlateCheck& check, const Config& config) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "plate-check scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    if (!check.applicable) {
        out << "plate-check not-applicable " << check.note << '\n';
        return out.str();
    }
    out << "plate-check temperature_max_error " << check.temperature_error
        << " flux_density_expected " << check.expected_flux_density
        << " flux_density_actual " << check.actual_flux_density
        << " flux_density_error " << check.flux_density_error
        << " energy_a_expected " << check.expected_energy_a
        << " energy_a_actual " << check.actual_energy_a
        << " energy_error " << check.energy_error
        << " cancellation " << check.cancellation
        << ' ' << (check.pass ? "PASS" : "FAIL") << ' ' << check.note << '\n';
    return out.str();
}
}  // namespace thermal
