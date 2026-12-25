# Why a captured planet can still fall inward

This check was developed after inspecting the continuations. It tests the normalization and sign of the stellar tide in the specified model. No approximation below determines a loss or a survival in the outcome tables.

## Circular limit in the pinned implementation

Use a circular A-b orbit. Let $M,m$ be the host and planet masses, $R$ the stellar radius, $n^2=G(M+m)/a^3$ and $\psi$ the true angle between stellar spin and orbital angular momentum. Let $\tau$ be the **stellar** lag. Take b to rotate synchronously along its orbit normal. In the constant-lag convention in [REBOUNDx 4.6.2](https://pypi.org/project/reboundx/4.6.2/) the stellar dissipative acceleration projected along the relative velocity has the following dependence.

$$
f_t = -6 k_{2,A}\tau n^2 \frac{m}{M}
       \left(\frac{R}{a}\right)^5 v
       \left(1-\frac{\Omega_A\cos\psi}{n}\right).
$$

The specific two-body energy is $-G(M+m)/(2a)$ and the circular speed is $v=na$. Substituting the tangential power $vf_t$ gives

$$
\frac{d(a^8)}{dt} = -96 k_{2,A}\tau G(M+m)\frac{m}{M}R^5
       \left(1-\frac{\Omega_A\cos\psi}{n}\right).
$$

This coefficient follows the pinned source's lag normalization. Other definitions of time lag or tidal quality factor need a separate conversion. [decay_test.c](decay_test.c) compares the formula with the unmodified library's relative acceleration and instantaneous work in six circular cases. These include synchronous spin, a faster aligned star driving outward motion and a retrograde configuration driving inward motion. The test uses no split force code or fitted coefficient.

## Comparison on measured intervals

[decay.py](decay.py) starts at the 10 kyr overlap check and uses the first retained state at least 100 kyr later, or the last available state of the initial split segment. It integrates the spin-projection factor by the trapezoid rule on the actual output times. The star's $k_{2,A}=0.03$ and its initial lag $1/(2 n_0 10^7)$ are fixed. The ratio in [decay_check.tsv](results/decay_check.tsv) compares the measured drop in $a^8$ with that prediction. Only complete, overlap-validated intervals with maximum **sampled** eccentricity no greater than 0.001 are summarized as nearly circular. Both resolutions are reported separately. Short, earlier-guarded or eccentric cases are retained.

Once b is nearly circular and synchronized, a slowly rotating or retrograde host can continue to take angular momentum out of the orbit. This gives a reason for interpreting first entry separately from later survival. The reduction omits eccentricity forcing, planet spin evolution, perturbers, conservative terms and changes to the stellar or planetary structure. Agreement verifies behavior under the adopted assumptions. It cannot calibrate the physical stellar lag, infer the real system's lifetime or replace integration of a close approach.
