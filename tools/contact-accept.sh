#!/bin/sh
# Contact (position-resolved, time-windowed) acceptance.
# Builds an independent AddressSanitizer tree and actually runs every junction
# scenario through the common review entry, plus the in-process numeric suite
# that checks the analytic plate reference and the 1e-8 J/m two-sided
# cancellation. Usage: sh tools/contact-accept.sh [asan-build-dir]
set -eu

root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
asan_build="${1:-$root/build-asan-contact}"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1}"

cmake -S "$root" -B "$asan_build" -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build "$asan_build" --parallel 4

suite="$asan_build/thermal-tests"
app="$asan_build/thermal-handoff"
"$suite" contact

plate="$root/fixtures/contact-plate.therm"
gap="$root/fixtures/contact-gap.therm"
pressure="$root/fixtures/contact-pressure.therm"
unchanged="$root/fixtures/contact-unchanged.therm"

# Analytic known-contact-resistance flat plate: temperature and flux checks
# (the thermal-tests contact suite additionally asserts 1e-10-level errors).
"$app" plate-check "$plate" | tee "$work/plate.out" | grep -E '^plate-check .* cancellation [0-9.e+-]+ PASS'

# Partial seam missing evidence: the run must succeed, the missing segment
# carries zero credit, the two proven zones stay handoff-ready and the probe
# over the gap is flagged unconfirmed.
"$app" run "$gap" "$work/gap.report"
"$app" verify "$gap" "$work/gap.report"
"$app" pause "$gap" 1 "$work/gap.cp"
"$app" contact-audit "$gap" "$work/gap.cp" > "$work/gap.audit"
grep -q '^contact-balance rows 3 missing-rows 1 .* balanced$' "$work/gap.audit"
grep -q '^contact-row stage 0 seam-mid 1 missing .* energy-a 0 energy-b 0 ' "$work/gap.audit"
grep -q '^specimen zone-west .* evidence-complete ready' "$work/gap.audit"
grep -q '^specimen zone-mid .* evidence-gap hold-evidence' "$work/gap.audit"
grep -q '^specimen zone-east .* evidence-complete ready' "$work/gap.audit"
grep -q '^confirmed-probe near-west confirmed specimen zone-west' "$work/gap.audit"
grep -q '^confirmed-probe near-mid gap specimen zone-mid' "$work/gap.audit"
grep -q '^confirmed-probe near-east confirmed specimen zone-east' "$work/gap.audit"
grep -q '^contact-balance 3 .* balanced$' "$work/gap.report"
grep -q '^handoff-specimen zone-mid evidence-gap hold-evidence' "$work/gap.report"
grep -q '^confirmed-probe near-mid gap zone-mid' "$work/gap.report"

# Pressure state change across a re-clamp time boundary: checkpoint resume must
# reproduce the full report byte for byte and both effective windows ledger.
"$app" run "$pressure" "$work/pressure.full"
"$app" pause "$pressure" 1 "$work/pressure.cp1"
"$app" resume "$pressure" "$work/pressure.cp1" "$work/pressure.resumed"
cmp "$work/pressure.full" "$work/pressure.resumed"
"$app" verify "$pressure" "$work/pressure.resumed"
"$app" pause "$pressure" 2 "$work/pressure.cp2"
"$app" contact-audit "$pressure" "$work/pressure.cp2" > "$work/pressure.audit"
grep -q '^contact-balance rows 2 missing-rows 0 .* balanced$' "$work/pressure.audit"
grep -q '^contact-row stage 0 reclamp-seam 0 unchanged 0 0.5 ' "$work/pressure.audit"
grep -q '^contact-row stage 1 reclamp-seam 1 pressure 0.5 1.2 ' "$work/pressure.audit"
grep -q '^specimen reclamp-box .* evidence-complete ready' "$work/pressure.audit"

# Same-layer no-change: one unchanged condition spanning two stages keeps two
# continuous ledger rows with the same provenance and cancellation.
"$app" run "$unchanged" "$work/unchanged.report"
"$app" verify "$unchanged" "$work/unchanged.report"
"$app" pause "$unchanged" 2 "$work/unchanged.cp"
"$app" contact-audit "$unchanged" "$work/unchanged.cp" > "$work/unchanged.audit"
grep -q '^contact-balance rows 2 missing-rows 0 .* balanced$' "$work/unchanged.audit"
test "$(grep -c 'NO-LOOSEN-RECORD' "$work/unchanged.audit")" -eq 2
grep -q '^specimen unchanged-box .* evidence-complete ready' "$work/unchanged.audit"

echo "contact ASan acceptance passed (build: $asan_build)"
