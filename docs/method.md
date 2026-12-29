# From a wave equation to a finite edit

All lengths below use µm. The phasor convention is $e^{-i\omega t}$. The field is a scalar out-of-plane electric component in a two-dimensional effective-index model. The layout is idealized and the chosen indices are fixed.

## Mesh, source and open boundaries

[solver.py](../src/etchback/solver.py) uses cell centres with spacing $h=0.032$. The 164 × 139 domain contains a 32 × 63 design window. The input and two output rails are 9 cells wide. Their centreline offsets are 0 and $\pm18h$. The design is symmetric about $y=0$. The fixed leads extend through the absorbers.

The relative permittivity is $\epsilon=n_l^2+\rho(n_h^2-n_l^2)$ with $n_l=1.44$ and $n_h=2.80$. The operator uses complex coordinate stretches $s_x$ and $s_y$. In each absorbing strip of thickness $d$, the corresponding stretch is $1+3.8i(\ell/d)^3$, where $\ell$ is the distance into the strip. In the interior both stretches are one. We multiply the equation by $h^2 s_xs_y$ and difference the divergence at cell faces. In operator notation,

$$
A E = h^2 \left[\partial_x \frac{s_y}{s_x}\partial_x E+
\partial_y \frac{s_x}{s_y}\partial_y E+k_0^2s_xs_y\epsilon E\right]=b.
$$

The outer ghost values vanish. This follows the complex stretch construction in [S. G. Johnson, *Notes on Perfectly Matched Layers*](https://arxiv.org/abs/2108.05348). A finite grid and finite absorber can still reflect waves. The exported checks include a second absorber thickness.

At a longitudinally uniform port we solve the transverse tridiagonal eigenproblem with zero exterior values and no transverse stretch. A mode satisfies

$$
\left[D_y^2+(k_0h)^2\epsilon(y)\right]\phi=4\sin^2(q/2)\phi,
\qquad \phi^T\phi=1.
$$

Here $D_y^2$ is the unscaled second difference. The largest eigenpair selects the incoming fundamental or the symmetric even mode of the two output guides. A plane step in the discrete lead adds phase $q$. The tails at the closed transverse edges are negligible for this example.

Let $Q$ be one inside the total-field region (starting at source column $s$) and zero to the left. The commutator source $[A,Q]E_\text{inc}$ for $E_\text{inc}(m)=\phi e^{iq(m-s)}$ has just two sheets. For left incidence,

$$
b_{s-1}=s_y\phi,\qquad b_s=-s_y\phi e^{-iq}.
$$

This injection has unit incident modal amplitude. Reverse excitation swaps the source and target ports. The incident-mode diagnostic in the CSV records what the input monitor sees, including tiny residual reflections from the finite absorber.

## Projected power

At a probe column $m$, set $u_m=\phi^TE_m$. The travelling amplitudes are

$$
a^\pm_m=\tfrac12u_m\ \pm\frac{u_{m+1}-u_{m-1}}{4i\sin q}.
$$

Substitute a sum of forward and backward discrete plane waves to recover each amplitude separately. The conserved discrete longitudinal flux in a uniform lossless section is proportional to $\operatorname{Im}(E_m^\dagger E_{m+1})$. A unit-norm mode contributes $\sin q$ times its squared amplitude. Hence

$$
T=\frac{\sin q_\text{out}}{\sin q_\text{in}}|a^+_\text{out}|^2,
\qquad R=|a^-_\text{in}|^2.
$$

These are projections onto specified modes. Radiation and other channels can account for power outside those two projections. The solver does not clamp either result to $[0,1]$.

The viewer crops the source and absorbing layers. Small marks on the guides show probe locations. The origin of the pixel inspector is the centre of the design window, with positive $y$ upward. Field magnitudes use the peak incident mode amplitude $E_0=\max \phi_\text{in}$. Colour contrast is nonlinear, with the same mapping in the legend. Sensitivity rescales per frame and uses a shared range when comparing with the seed.

## Adjoint and constrained variables

Write $pE=a^+_\text{out}$, $r=\sin q_\text{out}/\sin q_\text{in}$ and $T=r|pE|^2$. Ports and sources remain fixed, so $A\,dE=-(dA)E$. We solve

$$
A^\dagger z = r p^\dagger(p E),\qquad
\frac{\partial T}{\partial\rho_j}=-2\,\operatorname{Re}\left[\bar z_j (k_0h)^2 (n_h^2-n_l^2) E_j\right].
$$

The design window lies outside the absorbers. One forward solve and one conjugate-transpose solve share the same sparse LU factorization. The frequency-domain sensitivity approach is described by [Veronis, Dutton and Fan, *Method for sensitivity analysis of photonic crystal devices*](https://opg.optica.org/ol/abstract.cfm?uri=ol-29-19-2288).

[design.py](../src/etchback/design.py) mirrors 32 × 32 bounded variables, counting the centre row once. A normalized cone kernel with radius 0.120 smooths the result. Fixed input and output rails contribute to the filter at the two interfaces. For filtered density $v$ the projection is

$$
\rho=\frac{\tanh(\beta\eta)+\tanh(\beta(v-\eta))}
{\tanh(\beta\eta)+\tanh(\beta(1-\eta))},\qquad \eta=0.5.
$$

L-BFGS-B minimizes $0.01\,\mathrm{mean}(4\rho(1-\rho))-T$ on the variable box $[0,1]^{1024}$. The gradient passes through the projection derivative, the transposed symmetric filter and the mirror sum. The atlas displays the physical derivative of $T$ with respect to $\rho$, before the density penalty and this pullback. For background on filtering and projection see [Christiansen and Sigmund, *Inverse design in photonics by topology optimization*](https://arxiv.org/abs/2008.11816).

The projection strengths are 1, 3, 6, 12, 24 and 48. The first stage uses up to 14 accepted steps, and each subsequent stage up to 12. Each stage starts with the previous variables. The binary output uses $v\ge0.5$ and is solved afresh. Varying this last cut from 0.42 to 0.58 probes threshold sensitivity. A change of threshold has no calibrated correspondence to an etch bias in nm.

## A complete pixel flip

The [pixel experiment](../src/etchback/probe.py) starts from the binary mask for every trial. Let $j$ and $k$ be mirrored cells, $G=A^{-1}$ and $\delta=(1-2\rho_j)(k_0h)^2(n_h^2-n_l^2)$. Updating the corresponding diagonal entries gives

$$
E'=E-\delta(G_{:j} E'_j + G_{:k} E'_k).
$$

Both the baseline problem and the perturbed problem are mirror-symmetric. Consequently $E'_j=E'_k$ and the two-by-two system reduces to

$$
pE'=pE-\frac{\delta E_j\left[(pG)_j+(pG)_k\right]}{1+\delta(G_{jj}+G_{jk})}.
$$

For the centreline, omit every term involving $k$. The transpose solve gives $pG$. Small blocks of right-hand sides give the two selected entries of each Green column, using $G_{jk}=G_{kj}$ for this complex symmetric operator. The full inverse is never stored. The optimizer uses a Hermitian adjoint, while this finite-edit calculation needs an ordinary transpose.

The first-order prediction drops the denominator correction and linearizes squared amplitude. A whole pixel change can invalidate both simplifications. The check file records the maximum absolute transmission discrepancy between the update and fresh solves for the first, best, worst and last edits. Each finite trial is exact up to floating-point and solver error for this discrete model.
