#!/usr/bin/env bash
# Reproduce the checks without writing build products into the study.
set -euo pipefail
cd "$(dirname "$0")"
root=$PWD
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1
export UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
flags=(-std=c11 -Wall -Wextra -Werror)
source_file=src/cavity_qed_trk_cert.c
"${CC:-cc}" "${flags[@]}" -O3 "$source_file" -o "$build/fast"
"${CC:-cc}" "${flags[@]}" -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer \
    "$source_file" -o "$build/sanitised"

python3 -I -B verify.py > "$build/verification.json"
for kernel in fast sanitised; do
    for mode in plain optimised warnings; do
        case "$mode" in
            plain)     options=(-I -B) ;;
            optimised) options=(-I -O -B) ;;
            warnings)  options=(-I -B -W error) ;;
        esac
        python3 "${options[@]}" verify.py --kernel "$build/$kernel" > "$build/result"
        cmp "$build/verification.json" "$build/result"
        printf '%s %s matched\n' "$kernel" "$mode"
    done
done
(cd "$build" && sha256sum -c "$root/verification.sha256" && sha256sum verification.json)
"$build/sanitised" --bench
"$build/fast" --bench | tee "$build/benchmark"
awk -F= '/checks_per_second=/ { ok = ($NF+0 >= 20000000) } END { exit !ok }' "$build/benchmark"

cd lean
name=CavityQedTrkCert
export LEAN_PATH="$build"
lean -j1 -o "$build/$name.olean" "$name.lean" | tee "$build/axioms"
test "$(grep -Ec '^(private )?theorem ' "$name.lean")" -eq 25
test "$(grep -c 'does not depend on any axioms$' "$build/axioms")" -eq 25
test "$(sort -u "$build/axioms" | wc -l)" -eq 25
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v "$(command -v leanchecker)" --fresh CavityQedTrkCert 2> "$build/rss" || {
        cat "$build/rss" >&2
        exit 1
    }
else
    python3 -I -B - > "$build/rss" <<'PYTHON'
import resource
import subprocess
import sys

if sys.platform != "linux":
    raise SystemExit("the fallback requires Linux ru_maxrss in KiB")
subprocess.run(["leanchecker", "--fresh", "CavityQedTrkCert"], check=True, stdout=sys.stderr)
print("Maximum resident set size (kbytes)", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
PYTHON
fi
grep -E 'Maximum resident set size|Exit status' "$build/rss"
awk '/Maximum resident set size/ { ok = ($NF > 0 && $NF < 256000) } END { exit !ok }' "$build/rss"
