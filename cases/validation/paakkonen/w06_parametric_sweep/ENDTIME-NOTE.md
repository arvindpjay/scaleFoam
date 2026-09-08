# endTime shortened during the 2026-09-03 re-run

All six legs were launched with `endTime 18005` so that both Pääkkönen
windows (1.39 h and 4.98 h) could be read from one run. With twelve solver
processes sharing the machine the legs advanced at about 0.2 s of simulated
time per wall second, which put the 18005 s end more than a day away. Since
`runTimeModifiable` is on, `endTime` was changed live to **5105 s** in every
leg, which is the 1.39 h window (Pääkkönen 2016 Fig. 7, $Re = 6000$) plus the
100 s of phase-1 flow development and one write interval. The anchor's two
windows agree to 0.6 % (2.899 against 2.881 × 10⁻⁷ kg/m²s) and its
instantaneous rate varies by 0.09 % over 5 h, so the shorter window carries
the plate rate at that precision. Figure C13 fits a slope over every sample
after t = 10 s, so it is unaffected by where the run stops.
