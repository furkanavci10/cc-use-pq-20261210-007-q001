#include "tests/check.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include "evidence/contact-review.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unistd.h>

using namespace thermal;
namespace {
Config parse_text(const std::string& text) {
    std::istringstream input(text);
    return parse_config(input);
}

struct Scratch {
    std::filesystem::path path;
    Scratch() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-contact-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private test scratch");
        path = created;
    }
    ~Scratch() { std::error_code error; std::filesystem::remove_all(path, error); }
};

const std::string gap_text =
    "THERMAL 1\n"
    "grid 30 12 0.03 0.012\n"
    "clock 0.001 200000\n"
    "material layer-a 1.0 0.9 20000\n"
    "material layer-b 0.8 0.6 20000\n"
    "block 0 30 0 6 layer-a 20\n"
    "block 0 30 6 12 layer-b 20\n"
    "stage review 1.0 0 insulated insulated fixed 60 film 20 20\n"
    "probe near-west 5 6 26 1000\n"
    "probe near-mid 15 6 26 1000\n"
    "probe near-east 25 6 26 1000\n"
    "contact seam-west horizontal 6 0 10\n"
    "contact seam-mid horizontal 6 10 20\n"
    "contact seam-east horizontal 6 20 30\n"
    "contact-window seam-west 0 1 pressure 0.002 210000 P-W-11\n"
    "contact-window seam-mid 0 1 missing FIXTURE-SWAP-07\n"
    "contact-window seam-east 0 1 unchanged 0.0035 SEALED-BASELINE\n"
    "specimen zone-west 0 10 0 12\n"
    "specimen zone-mid 10 20 0 12\n"
    "specimen zone-east 20 30 0 12\n";

Config plate_config(double rc) {
    Config c;
    c.nx = 8;
    c.ny = 8;
    c.width = 0.08;
    c.height = 0.08;
    c.max_step = 0.02;
    c.step_budget = 200000;
    c.materials = {{"plate-a", 1.0, 1.0, 100000}, {"plate-b", 0.5, 0.5, 100000}};
    c.contacts.push_back({"interface", true, 4, 0, 8});
    c.contact_windows.push_back({0, 0.0, 1.0, ContactKind::pressure, rc, 120000.0, "PLATE-RC"});
    c.stages = {{"reference", 1.0,
        {{Boundary{BoundaryKind::fixed, 80.0, 0.0}, Boundary{BoundaryKind::fixed, 20.0, 0.0},
          Boundary{}, Boundary{}}},
        0.0}};
    c.probes = {{"left-if", 3, 3, -50.0, 1e16}, {"right-if", 4, 3, -50.0, 1e16}};
    for (std::size_t x = 0; x < c.nx; ++x) {
        c.blocks.push_back({x, x + 1, 0, c.ny, x < 4 ? 0U : 1U, 20.0});
    }
    c.specimens.push_back({"ready-box", 0, 8, 0, 8});
    return c;
}

void parsing_contract() {
    auto c = parse_text(gap_text);
    check(c.contacts.size() == 3 && c.specimens.size() == 3, "contact and specimen records parsed");
    check(c.contact_windows.size() == 3, "three effective windows parsed");
    check(c.contact_windows[0].range == 0 && c.contact_windows[0].kind == ContactKind::pressure &&
        c.contact_windows[0].rc == 0.002 && c.contact_windows[0].pressure == 210000.0 &&
        c.contact_windows[0].basis == "P-W-11", "pressure window fields");
    check(c.contact_windows[1].kind == ContactKind::missing && c.contact_windows[1].rc == 0.0 &&
        c.contact_windows[1].basis == "FIXTURE-SWAP-07", "missing window carries only provenance");
    check(c.contact_windows[2].kind == ContactKind::unchanged && c.contact_windows[2].rc == 0.0035,
        "unchanged window fields");
    const auto normalized = canonical_config(c);
    check(canonical_config(parse_text(normalized)) == normalized, "contact canonical form stable");
    auto changed = c;
    changed.contact_windows[0].rc = 0.0025;
    check(fingerprint(canonical_config(changed)) != fingerprint(normalized),
        "contact resistance is part of scenario identity");
    changed = c;
    changed.specimens[0].name = "other-zone";
    check(fingerprint(canonical_config(changed)) != fingerprint(normalized),
        "specimen scope is part of scenario identity");

    const std::string base =
        "THERMAL 1\n"
        "grid 10 6 1 0.6\nclock 0.05 100000\n"
        "material layer 1 1 18\n"
        "block 0 5 0 6 layer 4\nblock 5 10 0 6 layer 4\n"
        "stage review 1 0 insulated insulated insulated insulated\n"
        "probe p1 2 2 0 100\n";
    rejects([&] { parse_text(base + "contact seam vertical 10 0 6\n"
        "contact-window seam 0 1 pressure 0.01 1 P-1\n"); }, "cut outside");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window seam 0 1 pressure 0.01 1 P-1\n"
        "contact seam2 vertical 5 1 5\n"
        "contact-window seam2 0 1 unchanged 0.02 B-2\n"); }, "overlapping contact");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window ghost 0 1 pressure 0.01 1 P-1\n"); }, "unknown range");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact seam vertical 5 0 6\n"); }, "duplicate contact range");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window seam 0 0.4 unchanged 0.01 B1\n"
        "contact-window seam 0.4 0.9 pressure 0.02 1 P2\n"); }, "cover every staged");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window seam 0 1 weird 0.01 B1\n"); }, "unknown contact evidence");
    rejects([&] { parse_text(base + "contact seam sideways 5 0 6\n"
        "contact-window seam 0 1 unchanged 0.01 B1\n"); }, "orientation");
    rejects([&] { parse_text(base + "specimen box 0 10 0 9\n"); }, "invalid specimen");
    rejects([&] { parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window seam 0 1 missing ONLY-BASIS extra\n"); }, "unexpected trailing field");

    auto illegal_missing = parse_text(base + "contact seam vertical 5 0 6\n"
        "contact-window seam 0 1 missing M-1\n");
    illegal_missing.contact_windows[0].rc = 0.01;
    rejects([&] { validate(illegal_missing); }, "missing contact must not carry");
}

void plate_reference() {
    const double rc = 0.02;
    auto c = plate_config(rc);
    const auto network = build_plate_network(c);
    near(network.resistance, 0.14, 1e-14, "plate series areal resistance");
    near(network.flux_density, 60.0 / 0.14, 1e-12, "plate analytic flux density");
    near(network.center_temperature[3], 65.0, 1e-12, "left contact-adjacent temperature");
    near(network.center_temperature[4], 50.0, 1e-12, "right contact-adjacent temperature");
    for (std::size_t x = 0; x < c.nx; ++x) c.blocks[x].initial = network.center_temperature[x];

    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 1);
    for (std::size_t y = 0; y < c.ny; ++y) {
        for (std::size_t x = 0; x < c.nx; ++x) {
            near(run.field[c.cell(x, y)], network.center_temperature[x], 1e-10,
                "flat plate steady temperature profile");
        }
    }
    check(run.history[0].contacts.size() == 1, "one plate contact ledger row");
    const auto& row = run.history[0].contacts.front();
    const double expected_energy_a = -network.flux_density * c.height;
    near(row.energy_a, expected_energy_a, 1e-9, "plate side-A integrated heat");
    near(row.energy_b, -expected_energy_a, 1e-9, "plate side-B integrated heat");
    check(std::abs(row.energy_a + row.energy_b) <= contact_cancel_tolerance,
        "plate two-sided cancellation within 1e-8 J/m");
    const auto audit = audit_contacts(c, run);
    check(audit.balanced && audit.max_residual <= contact_cancel_tolerance, "plate audit balanced");
    const auto check_result = check_plate_reference(c);
    check(check_result.pass, "plate-check passes: " + check_result.note);
    near(check_result.temperature_error, 0.0, 1e-10, "plate-check temperature error");
    near(check_result.flux_density_error, 0.0, 1e-9, "plate-check flux error");

    // A larger known contact resistance must reduce the transmitted flux and
    // deepen the interface temperature drop; the rc is genuinely wired in.
    auto wide = plate_config(0.1);
    const auto wide_network = build_plate_network(wide);
    for (std::size_t x = 0; x < wide.nx; ++x) wide.blocks[x].initial = wide_network.center_temperature[x];
    Integrator wide_solver(wide);
    auto wide_run = wide_solver.begin();
    wide_solver.advance(wide_run, 1);
    const auto& wide_row = wide_run.history[0].contacts.front();
    check(std::abs(wide_row.energy_a) < std::abs(row.energy_a),
        "higher contact resistance transmits less energy");
    near(wide_network.resistance, 0.22, 1e-14, "higher rc total resistance");
    check(wide_network.center_temperature[3] - wide_network.center_temperature[4] >
        network.center_temperature[3] - network.center_temperature[4],
        "contact resistance enlarges the interface temperature jump");
}

void schedule_segments() {
    auto c = parse_text(
        "THERMAL 1\n"
        "grid 10 6 1 0.6\nclock 0.05 100000\n"
        "material layer 1 1 1000\n"
        "block 0 10 0 6 layer 4\n"
        "stage one 1 0 insulated insulated insulated insulated\n"
        "probe p1 2 2 0 100\n"
        "contact seam horizontal 3 0 10\n"
        "contact-window seam 0 0.4 unchanged 0.1 BASE-0\n"
        "contact-window seam 0.4 1 pressure 0.01 50000 PRESS-1\n");
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 1);
    const auto& stage = run.history[0];
    check(stage.contacts.size() == 2, "window boundary inside a stage splits schedule segments");
    check(stage.contacts[0].kind == ContactKind::unchanged && stage.contacts[0].rc == 0.1 &&
        stage.contacts[0].t0 == 0.0 && stage.contacts[0].t1 == 0.4, "first effective window row");
    check(stage.contacts[1].kind == ContactKind::pressure && stage.contacts[1].rc == 0.01 &&
        stage.contacts[1].t0 == 0.4 && stage.contacts[1].t1 == 1.0 &&
        stage.contacts[1].pressure == 50000.0, "second effective window row");
    for (const auto& row : stage.contacts) {
        check(std::abs(row.energy_a + row.energy_b) <= contact_cancel_tolerance,
            "scheduled segment cancellation");
    }
    check(stage.steps == 20, "uniform substeps hit both window endpoints exactly");
}

void partial_gap_and_independent_handoff() {
    Scratch scratch;
    auto c = parse_text(gap_text);
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, c.stages.size());

    const auto& rows = run.history[0].contacts;
    check(rows.size() == 3, "three position segments each record a ledger row");
    const ContactRow* west = nullptr;
    const ContactRow* mid = nullptr;
    const ContactRow* east = nullptr;
    for (const auto& row : rows) {
        if (row.range == 0) west = &row;
        if (row.range == 1) mid = &row;
        if (row.range == 2) east = &row;
        check(std::abs(row.energy_a + row.energy_b) <= contact_cancel_tolerance,
            "partial-gap row cancellation within 1e-8 J/m");
        check(std::isfinite(row.energy_a) && std::isfinite(row.energy_b), "finite contact energy");
    }
    check(mid != nullptr && mid->kind == ContactKind::missing && mid->rc == 0.0,
        "missing segment has no contact impedance");
    check(mid->energy_a == 0.0 && mid->energy_b == 0.0 &&
        mid->gross_a_to_b == 0.0 && mid->gross_b_to_a == 0.0,
        "unproven segment credits zero contact heat in the evidence trial");
    check(west != nullptr && east != nullptr &&
        std::abs(west->energy_a) > 0.0 && std::abs(east->energy_a) > 0.0,
        "proven segments carry real two-sided energy");

    // Aggregate the two sides over the whole trial for each effective range.
    for (std::size_t r = 0; r < c.contacts.size(); ++r) {
        double sum_a = 0, sum_b = 0;
        for (const auto& stage : run.history) {
            for (const auto& row : stage.contacts) {
                if (row.range == r) {
                    sum_a += row.energy_a;
                    sum_b += row.energy_b;
                }
            }
        }
        check(std::abs(sum_a + sum_b) <= contact_cancel_tolerance,
            "aggregated same-range two-sided net energy cancels within 1e-8 J/m");
    }

    const auto audit = audit_contacts(c, run);
    check(audit.balanced && audit.max_residual <= contact_cancel_tolerance, "gap audit balanced");
    check(audit.missing_rows == 1, "exactly one missing ledger row");
    check(audit.specimens.size() == 3, "three spatial specimen scopes");
    const SpecimenVerdict* west_zone = nullptr;
    const SpecimenVerdict* mid_zone = nullptr;
    const SpecimenVerdict* east_zone = nullptr;
    for (const auto& verdict : audit.specimens) {
        if (verdict.name == "zone-west") west_zone = &verdict;
        if (verdict.name == "zone-mid") mid_zone = &verdict;
        if (verdict.name == "zone-east") east_zone = &verdict;
    }
    check(west_zone && west_zone->evidence_complete && west_zone->handoff == "ready" &&
        west_zone->probes.size() == 1 && west_zone->probes[0] == "near-west" &&
        west_zone->ranges.size() == 1 && west_zone->ranges[0] == "seam-west",
        "evidence-complete west zone is handoff-ready");
    check(mid_zone && !mid_zone->evidence_complete && mid_zone->handoff == "hold-evidence" &&
        mid_zone->probes.size() == 1 && mid_zone->probes[0] == "near-mid",
        "missing-evidence zone is held, not rejected as a tool failure");
    check(east_zone && east_zone->evidence_complete && east_zone->handoff == "ready",
        "unchanged east zone is handoff-ready");
    const ProbeConfirmation* near_west = nullptr;
    const ProbeConfirmation* near_mid = nullptr;
    const ProbeConfirmation* near_east = nullptr;
    for (const auto& confirmation : audit.confirmations) {
        if (confirmation.probe == "near-west") near_west = &confirmation;
        if (confirmation.probe == "near-mid") near_mid = &confirmation;
        if (confirmation.probe == "near-east") near_east = &confirmation;
    }
    check(near_west && near_west->status == "confirmed" && near_west->specimen == "zone-west",
        "west seam probe exposure confirmed from proven pressure contact");
    check(near_mid && near_mid->status == "gap" && near_mid->specimen == "zone-mid",
        "probe over the missing segment is flagged unconfirmed");
    check(near_east && near_east->status == "confirmed", "east unchanged probe confirmed");

    // The common run/report entry still publishes and verifies the gap case.
    const auto gap_report = scratch.path / "gap.report";
    save_report(gap_report, c, run);
    verify_report(gap_report, c);
    const auto report_text = read_file(gap_report, 8 * 1024 * 1024);
    check(report_text.find("contact-balance 3 ") != std::string::npos &&
        report_text.find(" balanced\n") != std::string::npos, "report carries balanced contact block");
    check(report_text.find("handoff-specimen zone-mid evidence-gap hold-evidence") != std::string::npos,
        "report carries the held zone verdict");
    check(report_text.find("confirmed-probe near-mid gap zone-mid") != std::string::npos,
        "report carries evidence-gated probe exposure");
    const auto focused = inspect_report(report_text, "near-mid");
    check(focused.find("confirmed-probe near-mid gap") != std::string::npos,
        "inspect exposes the confirmation line");

    // Checkpoint round trip preserves the two-sided ledger exactly enough.
    const auto checkpoint = scratch.path / "gap.checkpoint";
    save_checkpoint(checkpoint, c, run);
    const auto restored = load_checkpoint(checkpoint, c);
    const auto restored_audit = audit_contacts(c, restored);
    check(restored_audit.balanced && restored_audit.rows.size() == audit.rows.size(),
        "contact ledger survives checkpoint handoff");
    for (std::size_t i = 0; i < audit.rows.size(); ++i) {
        check(std::abs(restored_audit.rows[i].energy_a - audit.rows[i].energy_a) <= 1e-12 &&
            std::abs(restored_audit.rows[i].energy_b - audit.rows[i].energy_b) <= 1e-12,
            "checkpoint preserves side energies");
    }

    // An independent, fully evidenced specimen is processed and handed over
    // regardless of the missing segment in the other case.
    auto ready = plate_config(0.004);
    const auto ready_network = build_plate_network(ready);
    for (std::size_t x = 0; x < ready.nx; ++x) ready.blocks[x].initial = ready_network.center_temperature[x];
    Integrator ready_solver(ready);
    auto ready_run = ready_solver.begin();
    ready_solver.advance(ready_run, ready.stages.size());
    const auto ready_audit = audit_contacts(ready, ready_run);
    check(ready_audit.specimens.size() == 1 && ready_audit.specimens.front().handoff == "ready" &&
        ready_audit.specimens.front().evidence_complete && ready_audit.missing_rows == 0,
        "independent evidence-complete specimen is handoff-ready");
    const auto ready_report = scratch.path / "ready.report";
    save_report(ready_report, ready, ready_run);
    verify_report(ready_report, ready);
    const auto ready_text = read_file(ready_report, 8 * 1024 * 1024);
    check(ready_text.find("handoff-specimen ready-box evidence-complete ready") != std::string::npos,
        "independent specimen report states ready");
    check(ready_text.find("outcome within") != std::string::npos,
        "independent specimen with generous limits hands off as within");
}

void baseline_without_contacts_unchanged() {
    auto c = base(10, 6);
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 1);
    const auto report = make_report(c, run);
    check(report.find("contact-balance") == std::string::npos,
        "scenarios without contacts keep the legacy report shape");
    check(run.history[0].contacts.empty(), "no contact rows without contact records");
}
}  // namespace

void contact() {
    parsing_contract();
    plate_reference();
    schedule_segments();
    partial_gap_and_independent_handoff();
    baseline_without_contacts_unchanged();
    std::cout << "contact cases passed\n";
}
