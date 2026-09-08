# f147_v020, landing attempt 2

$E_a = 147700$ J/mol at $A_r = 2.0107\times10^{15}$ mol/(m² s), the value the elasticity of 0.366
carried from `../ea147t_pair` predicted from attempt 1.

Rate on the 605 to 1205 s window: $3.334525\times10^{-7}$ kg/(m² s) CaCO₃, 10.6311 µm/day, which
is 2.096 of `../d54_v020`'s own rate, so 109.6 % high against the 2 % the landing allows.

The two attempts give the local elasticity directly:

$$\frac{\partial \ln \dot m_d}{\partial \ln A_r}
  = \frac{\ln\left(3.334525\times10^{-7}/4.100884\times10^{-8}\right)}
         {\ln\left(2.0107\times10^{15}/4.9520\times10^{13}\right)} = 0.566,$$

against the 0.366 measured on the old geometry, which is why one step from the prior estimate
overshot. Attempt 3 uses 0.566 and lands at $A_r = 5.4360\times10^{14}$ mol/(m² s).

This leg is also the clearest single piece of evidence for the transport ceiling in the record:
at this pre-exponential the 0.20 m/s leg depletes the wall row's calcium by 9.24 % and its mean
wall saturation ratio falls to 11.68, while the 0.27, 0.33 and 0.40 m/s legs at the same
pre-exponential deplete it by 0.32 %, 0.14 % and 0.06 % and sit at 22.8, 22.5 and 22.3. The
velocity dependence measured at this pre-exponential is therefore a depletion artefact and is
not reported as target T2.
