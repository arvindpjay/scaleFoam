#!/bin/bash
# Byte comparison of the factor-off path against a binary built from another
# commit.  Usage:
#
#   ./regression_baseline.sh /path/to/other/bin
#
# Runs the a0_off sub-case a second time, in _baseline_off, with the binary in
# the directory given, and compares every field the two runs wrote.
cd "${0%/*}" || exit 1

BASE_BIN="$1"
if [ -z "$BASE_BIN" ] || [ ! -x "$BASE_BIN/scaleFoam" ]; then
    echo "usage: $0 <directory holding the comparison scaleFoam binary>"
    exit 2
fi

if [ ! -d a0_off ]; then
    python3 t05_generate.py
fi

rm -rf _baseline_off
cp -r template _baseline_off
cp a0_off/Allrun _baseline_off/Allrun
cp a0_off/system/fluid/changeDictionaryDict \
   _baseline_off/system/fluid/changeDictionaryDict
chmod +x _baseline_off/Allrun

( cd _baseline_off && PATH="$BASE_BIN:$PATH" ./Allrun > allrun.out 2>&1 )
echo "baseline run exit $?"

python3 - <<'PYEOF'
import filecmp, os
new, base = "a0_off", "_baseline_off"
diff, same = [], 0
for t in sorted(os.listdir(new)):
    p = os.path.join(new, t)
    if not os.path.isdir(p):
        continue
    try:
        float(t)
    except ValueError:
        continue
    for dirpath, _d, files in os.walk(p):
        for fn in files:
            a = os.path.join(dirpath, fn)
            b = a.replace(new, base, 1)
            if not os.path.exists(b):
                diff.append(a + " (missing in the baseline run)")
                continue
            if filecmp.cmp(a, b, shallow=False):
                same += 1
            else:
                diff.append(a)
print("%d files byte-identical, %d differing" % (same, len(diff)))
for d in diff:
    print("  " + d)
PYEOF
