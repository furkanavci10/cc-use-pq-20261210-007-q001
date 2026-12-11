#!/bin/sh
set -eu
root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build="${1:-$root/build}"
app="$build/thermal-handoff"
test_suite="$build/thermal-tests"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
scene="$root/fixtures/handoff.therm"
"$test_suite" numerics
"$app" run "$scene" "$work/full"
"$app" pause "$scene" 2 "$work/checkpoint"
"$app" resume "$scene" "$work/checkpoint" "$work/resumed"
cmp "$work/full" "$work/resumed"
"$app" verify "$scene" "$work/resumed"
"$app" inspect "$work/resumed" west-rim > "$work/west"
grep '^reading west-rim transfer ' "$work/west"
grep '^outcome review$' "$work/west"
"$app" section "$scene" "$work/checkpoint" 0 9 2 12 6
"$app" measure "$root/fixtures/memory.therm" 98304

# Position-resolved, time-windowed contact review: pressure state change,
# partial seam missing evidence and same-layer no-change, plus the known
# contact-resistance flat-plate reference and the 1e-8 J/m two-sided cancel.
"$test_suite" contact
for contact_scene in contact-plate contact-gap contact-pressure contact-unchanged; do
  "$app" run "$root/fixtures/$contact_scene.therm" "$work/$contact_scene.report"
  "$app" verify "$root/fixtures/$contact_scene.therm" "$work/$contact_scene.report"
done
"$app" plate-check "$root/fixtures/contact-plate.therm" | grep -E '^plate-check .* PASS'
"$app" pause "$root/fixtures/contact-gap.therm" 1 "$work/contact-gap.cp"
"$app" contact-audit "$root/fixtures/contact-gap.therm" "$work/contact-gap.cp" > "$work/contact-gap.audit"
grep -q '^contact-balance rows 3 missing-rows 1 .* balanced$' "$work/contact-gap.audit"
grep -q '^contact-row stage 0 seam-mid 1 missing .* energy-a 0 energy-b 0 ' "$work/contact-gap.audit"
grep -q '^confirmed-probe near-west confirmed specimen zone-west' "$work/contact-gap.audit"
grep -q '^confirmed-probe near-mid gap specimen zone-mid' "$work/contact-gap.audit"
grep -q '^specimen zone-mid .* evidence-gap hold-evidence' "$work/contact-gap.audit"
"$app" pause "$root/fixtures/contact-pressure.therm" 1 "$work/contact-pressure.cp1"
"$app" resume "$root/fixtures/contact-pressure.therm" "$work/contact-pressure.cp1" "$work/contact-pressure.resumed"
cmp "$work/contact-pressure.report" "$work/contact-pressure.resumed"
"$app" pause "$root/fixtures/contact-pressure.therm" 2 "$work/contact-pressure.cp2"
"$app" contact-audit "$root/fixtures/contact-pressure.therm" "$work/contact-pressure.cp2" > "$work/contact-pressure.audit"
grep -q '^contact-balance rows 2 missing-rows 0 .* balanced$' "$work/contact-pressure.audit"
grep -q '^contact-row stage 1 reclamp-seam 1 pressure 0.5 1.2 ' "$work/contact-pressure.audit"
"$app" pause "$root/fixtures/contact-unchanged.therm" 2 "$work/contact-unchanged.cp"
"$app" contact-audit "$root/fixtures/contact-unchanged.therm" "$work/contact-unchanged.cp" > "$work/contact-unchanged.audit"
grep -q '^contact-balance rows 2 missing-rows 0 .* balanced$' "$work/contact-unchanged.audit"
test "$(grep -c 'NO-LOOSEN-RECORD' "$work/contact-unchanged.audit")" -eq 2
echo "contact scenarios accepted"
