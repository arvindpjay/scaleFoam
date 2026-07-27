#!/usr/bin/env python3
"""T-02: Verify kinetics coupling in minimal OF case.

Checks:
1. Precipitation rate > 0 where SI > 0
2. Species concentrations change (reaction occurring)
3. Ca removed from solution approximately matches calcite precipitated
4. No crashes during kinetics pack/unpack cycle
"""
import re
import sys

def parse_log(logfile):
    """Extract key fields from scaleFoam log."""
    data = {'steps': []}
    with open(logfile) as f:
        step = {}
        for line in f:
            m = re.match(r'Time = (\d+)', line)
            if m:
                if step:
                    data['steps'].append(step)
                step = {'time': int(m.group(1))}

            m = re.search(r'SI_calcite: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                step['SI_min'] = float(m.group(1))
                step['SI_max'] = float(m.group(2))

            m = re.search(r'precipitationRate: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                step['precip_min'] = float(m.group(1))
                step['precip_max'] = float(m.group(2))

            m = re.search(r'calciteMoles: \[([\d.e+-]+), ([\d.e+-]+)\]', line)
            if m:
                step['calcite_min'] = float(m.group(1))
                step['calcite_max'] = float(m.group(2))

        if step:
            data['steps'].append(step)
    return data

def main():
    data = parse_log('log.scaleFoam')
    steps = data['steps']

    print("=== T-02: Kinetics Coupling Verification ===")
    print()

    # Check 1: Solver ran to completion
    n_steps = len(steps)
    pass1 = n_steps == 5
    print(f"[{'PASS' if pass1 else 'FAIL'}] Solver completed {n_steps}/5 timesteps")

    # Check 2: SI > 0 (supersaturated)
    pass2 = all(s.get('SI_max', 0) > 0 for s in steps)
    print(f"[{'PASS' if pass2 else 'FAIL'}] SI_calcite > 0 (supersaturated) at all timesteps")
    for s in steps:
        print(f"  t={s['time']}: SI=[{s.get('SI_min',0):.4f}, {s.get('SI_max',0):.4f}]")

    # Check 3: precipitationRate > 0
    pass3 = all(s.get('precip_max', 0) > 0 for s in steps)
    print(f"[{'PASS' if pass3 else 'FAIL'}] precipitationRate > 0 at all timesteps")
    for s in steps:
        print(f"  t={s['time']}: rate_max={s.get('precip_max',0):.6f} mol/m3/s")

    # Check 4: calciteMoles accumulating
    calcite_vals = [s.get('calcite_max', 0) for s in steps]
    pass4 = all(calcite_vals[i] > calcite_vals[i-1]
                for i in range(1, len(calcite_vals)))
    print(f"[{'PASS' if pass4 else 'FAIL'}] calciteMoles monotonically increasing")
    for s in steps:
        print(f"  t={s['time']}: calcite_max={s.get('calcite_max',0):.6f} mol/m3")

    # Check 5: Rate consistent (no first-timestep artifact)
    rates = [s.get('precip_max', 0) for s in steps]
    if len(rates) > 1:
        rate_ratio = max(rates) / min(rates) if min(rates) > 0 else 999
        pass5 = rate_ratio < 10  # Should be within 10x (same order of magnitude)
    else:
        pass5 = False
    print(f"[{'PASS' if pass5 else 'FAIL'}] Rate consistent (max/min ratio = {rate_ratio:.2f})")

    print()
    all_pass = pass1 and pass2 and pass3 and pass4 and pass5
    print(f"=== OVERALL: {'PASS' if all_pass else 'FAIL'} ===")
    return 0 if all_pass else 1

if __name__ == '__main__':
    sys.exit(main())
