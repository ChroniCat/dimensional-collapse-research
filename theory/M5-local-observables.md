# M5: finite causal measurements of the target-space endpoint dimension

## 1. Result and scope

There is a compact, finite-duration response channel that distinguishes the
three-large-space-dimensional initial free fermion endpoint from the
two-large-space-dimensional final free fermion endpoint without consulting
the strong-coupling end of the linear-dilaton space.  For the protocol below,
the normalized initial response is exactly zero by causal support, whereas
the final response has a strictly positive analytic lower bound.  The
protocol can be translated to arbitrarily late times in the stationary HE9
endpoint while keeping its duration, spatial extent and maximum coupling
fixed.

The statements concern the canonical, free, lowest Ramond target-space
field, with specified internal-mode preparation.  They do not establish
that the entire finite-X+ transition already obeys this endpoint equation,
that the background remains stationary after all quantum corrections, or
that an unknown incoming state supplies a noise-free detector.  The result
is a local replacement for the whole-space spectral probes in
[M5-target-space-probe.md](M5-target-space-probe.md), under their explicitly
stated endpoint assumptions.

At the default dimensionless scales

\[
 a=1,\qquad \delta=\tfrac12,\qquad L=4,\qquad T=8,
\]

the signal is

\[
 \boxed{A_3=0,\qquad A_2=0.00542613674918124\ldots}
\]

and its analytic certificate, independent of numerical integration, is

\[
 \boxed{0.00291376473902483\ldots\le A_2
       \le0.0326686413642262\ldots.}
\]

Here A is a signed transfer amplitude extracted from a fermionic
anticommutator, not a probability.  Its sign convention, state dependence
and detector interpretation are specified below.

## 2. Endpoint field, slices, and what is being probed

Hellerman and Swanson identify the canonically normalized lowest HE9
Ramond field as a massless adjoint Majorana fermion; its equation is the
ordinary massless Dirac equation.  The lowest normalizable NS modes instead
have mass squared 1/(4 alpha').  The input is their section 5.1 and Table 2,
not a deduction from the growing worldsheet oscillator mass.  See
[arXiv:0710.1628](https://arxiv.org/html/0710.1628v2#S5.SS1).

After the spectator rectangular T6 compactification used in the preceding
rounds, let d denote the number of noncompact spatial directions.  On the
zero internal-momentum sector of the selected massless target field,

\[
 H_d=-i\sum_{j=1}^{d}\alpha^j\partial_j,\qquad
 H_d^2=-\Delta_d,\qquad U_d(t)=e^{-itH_d},
 \quad d\in\{3,2\}.
\]

The canonical field is chi = exp(-Phi) psi.  This maps its dilaton-weighted
one-particle inner product unitarily to ordinary L2.  It is the same
canonical fermion operator used in the previous target-space probe; the
weighted scalar Laplacian is a different operator and cannot be substituted.

The two endpoint experiments use their respective inertial slices.  At the
initial endpoint the time is X0.  At the final endpoint it is

\[
 T_{\rm late}=\frac{2X^-}{\beta\ell_s},\qquad
 S=\frac{\beta\ell_s}{2}X^+-T_{\rm late},\qquad
 \Phi=\Phi_0+\frac{S}{2\ell_s}.
\]

T in the protocol below denotes a positive elapsed inertial time in the
endpoint under discussion.  It must not be read as the same Cauchy slicing
through the transition: T_late is null with respect to the initial metric.
Nor is the normalized spin/color trace an assertion that the initial and
final spin spaces have the same multiplicity or that a transition map
between them has been constructed.

The internal zero-mode preparation is a constant normalized profile around
the spectator T6, within the selected zero-winding, lowest Ramond target
branch.  It is extended over this compact space and local in all the large
spatial directions.  It requires prepared, calibrated internal profiles;
an arbitrary source at an internal point does not satisfy it.  Finite
deviations from zero internal momentum are budgeted in section 7.  Coupling
to other string branches is not estimated here.

## 3. A finite-support CAR transfer amplitude

Choose two nonnegative spatial packets g_A and g_B, both normalized in L2
and supported in balls of radius a.  Their centers have the same dilaton
coordinate S0 and are separated by L along X2, perpendicular to S.  Thus,
in final large-space coordinates ordered as (S,X2), the centers are
(S0,0) and (S0,L).  In the position-integral implementation the numerical
coordinate order is (X2,S); this is only a rotation of the radial packets.

The source pulse h_delta(s) is supported on [-delta,delta], and the detector
pulse h_delta(t-T) on [T-delta,T+delta].  Both pulses are nonnegative and
have integral one.  Take T>2 delta so every detector time follows every
source time.  With s_spin the spin multiplicity, define

\[
 A_d(T,L)=-\frac{1}{s_{\rm spin}}\operatorname{tr}_{\rm spin}
 \int ds\,dt\;h_\delta(s)h_\delta(t-T)
 \langle g_B,U_d(t-s)g_A\rangle.
 \tag{1}
\]

A color average is understood and cancels from this normalization.  The
operator Green function of i partial_t - H differs by the conventional
factor -i theta(t-s); equation (1) removes that fixed phase.  The extra
minus sign in (1) makes the strict interior two-dimensional channel
positive.  It is not a positivity property of an arbitrary Dirac matrix
element.

In the free canonical theory,

\[
 \{\chi(t,x),\chi^\dagger(s,y)\}=U_d(t-s;x,y),
\]

so (1) is a smeared CAR response, linear in the retarded transfer matrix.
It uses the full local field, including both frequency signs.  The compact
spatial smearing is not a strictly positive-energy one-particle packet.
A positive-frequency projection would change the support properties and
cannot be silently inserted into the proof.
One can represent its measurement by auxiliary fermionic source and
detector modes with parity-even bilinear exchange couplings, and reconstruct
the signed transfer from calibrated phases and spin channels.  No
c-number source with an unphysical odd-fermion expectation value is
required.  This identifies a response channel; it does not by itself
provide a full detector noise or preparation model.

The adjoint fermion is gauge charged.  A gauge-invariant realization needs
gauge-covariant source/detector modes and parallel transport for the color
indices, including the spatial smearings.  We use the zero gauge-field
background, in which these transporters reduce to the identity.  A bare
charged one-point function is not being called an observable.  The
potential norm in section 7 is specified in this common canonical frame.

For the exact free quadratic evolution the CAR kernel is independent of
the state.  Occupations, Wightman functions, event rates, detector noise,
and the backreaction of an unknown state are not fixed by it.  Those
distinctions become essential when assessing persistence in section 8.

## 4. The support theorem and a strict positive signal

Let G_d be the scalar wave retarded kernel, with Fourier transform
sin(|k|t)/|k| at positive t.  Then

\[
 U_d(t,x)=(\partial_t-\alpha\cdot\nabla)G_d(t,x),\qquad
 \frac{\operatorname{tr}U_d}{s_{\rm spin}}=\partial_tG_d,
 \tag{2}
\]

because every spatial alpha matrix is traceless.  The relevant kernels are

\[
 G_3(t,r)=\frac{\delta(t-r)}{4\pi r},\qquad
 G_2(t,r)=\frac{\theta(t-r)}{2\pi\sqrt{t^2-r^2}}.
 \tag{3}
\]

Choose

\[
 \boxed{T-2\delta>L+2a.}\tag{4}
\]

For every source/detector pair, t-s is strictly greater than its spatial
separation.  The supports are a positive distance from the lightcone
singularity.  In d=3, all of (2) is supported on the cone, hence A3=0
exactly.  This includes the derivatives of the delta distribution.

Inside the d=2 lightcone,

\[
 -\partial_tG_2(t,r)=K_2(t,r)
       =\frac{t}{2\pi(t^2-r^2)^{3/2}}>0.
 \tag{5}
\]

The kernel decreases in t and increases in r:

\[
 \partial_tK_2=-\frac{2t^2+r^2}{2\pi(t^2-r^2)^{5/2}}<0,
 \qquad
 \partial_rK_2=\frac{3tr}{2\pi(t^2-r^2)^{5/2}}\ge0.
\]

Let B2 denote the L1 norm of either d=2 spatial packet.  By positivity of
both packets and both pulses,

\[
 \boxed{
 B_2^2K_2(T+2\delta,\max(0,L-2a))\le A_2\le
 B_2^2K_2(T-2\delta,L+2a).
 }\tag{6}
\]

This is an analytic enclosure of the exact integral, rather than a
statistical error bar or an estimated numerical quadrature error.  Its
strictly positive lower bound establishes the endpoint distinction.

### Explicit normalized compact profiles

Set

\[
 I_{d,p}=\int_{|u|<1}(1-|u|^2)^p d^du
        =\frac{\pi^{d/2}\Gamma(p+1)}{\Gamma(p+1+d/2)},
\]

\[
 g_{a,d}(x)=\frac{a^{-d/2}}{\sqrt{I_{d,6}}}
                 (1-|x|^2/a^2)_+^3,
 \qquad
 h_\delta(t)=\frac{(1-t^2/\delta^2)_+^3}{\delta I_{1,3}},
 \qquad I_{1,3}=\frac{32}{35}.
 \tag{7}
\]

These profiles are C2 with compact support; their required weak derivatives
are integrable.  Direct integration gives norm(g)_2=1, norm(h)_1=1 and

\[
 B_d^2=a^d\frac{I_{d,3}^2}{I_{d,6}},\qquad
 B_2^2=\frac{7\pi a^2}{16}.
\]

For the default protocol, all source/detector times differ by at least 7
and all spatial distances are at most 6.  Equation (6) becomes

\[
 \frac{63}{32\,77^{3/2}}\le A_2\le
 \frac{49}{32\,13^{3/2}}.
 \tag{8}
\]

No sharp temporal energy projection is present.  The exact zero in d=3
uses the true finite-support retarded kernel, not a band-limited kernel
whose lightcone support would have been smeared.

## 5. Two independent numerical representations and an error certificate

Write

\[
 F_\nu(z)=\Gamma(\nu+1)(2/z)^\nu J_\nu(z),\qquad F_\nu(0)=1.
\]

With Fourier convention ghat(k)=integral g(x) exp(-ik.x) dx,

\[
 \widehat g_{a,d}(k)=B_d F_{3+d/2}(ka),\qquad
 \widehat h_\delta(k)=F_{7/2}(k\delta).
\]

The radial Fourier formulas are

\[
 A_2=-\frac{1}{2\pi}\int_0^\infty dk\;k\widehat g_{a,2}(k)^2
     \widehat h_\delta(k)^2J_0(kL)\cos(kT),
 \tag{9}
\]

\[
 A_3=-\frac{1}{2\pi^2}\int_0^\infty dk\;k^2\widehat g_{a,3}(k)^2
     \widehat h_\delta(k)^2\frac{\sin(kL)}{kL}\cos(kT).
 \tag{10}
\]

The sign agrees with (1) and (5).  The independent position computation
integrates the positive kernel K2 against the four positive profiles.
The solver uses Gauss-Jacobi radial/time weights and uniform angle nodes;
the audit uses Gauss-Legendre nodes with the polynomial weights explicitly
inserted.  Fourier integration in the solver is adaptive, while the audit
uses a fixed 2048-point Gauss-Legendre rule.

There is also a rigorous absolute Fourier truncation bound.  Three weak
integrations by parts in the pulse give

\[
 |\widehat h_\delta(k)|\le\frac{C_h}{|k|^3},\qquad
 C_h=\|h_\delta'''\|_1=\frac{273}{8\delta^3}.
\]

The explicit packet has

\[
 \|\Delta g_{a,2}\|_2^2=\frac{672}{5a^4},\qquad
 \|\Delta g_{a,3}\|_2^2=\frac{585}{2a^4}.
\]

Using Parseval and |cos(kT) exp(ik.x)|<=1,

\[
 \boxed{|A_d-A_d^{[0,K]}|
 \le\frac{C_h^2\|\Delta g_{a,d}\|_2^2}{K^{10}}.}
 \tag{11}
\]

The bound follows by estimating the pulse transform by C_h^2/k^6 and
using k^-6 <= k^4/K^10 in the omitted region.  At K=64 for the default
protocol it is 8.688101e-12 in d=2 and 1.890826e-11 in d=3.

The default Fourier and position results agree to less than 7e-17.  Across
five delays in the audit, the maximum difference between independent
Fourier implementations is 2.89e-14 and the maximum difference between
independent positive position implementations is 8.68e-18.  These are
observed numerical cross-checks.  Adaptive quadrature's reported error is
not presented as interval arithmetic.  Equations (6), (8) and (11) are the
analytic controls.

K is a numerical integration cutoff only.  The experiment still has
compact time support and nonzero high-frequency tails.  In particular,
choosing all length scales much larger than ell_s is not a numerical
estimate of coupling to other string states, alpha' corrections or the
finite-quench target operator.  Those require additional dynamics and
source-coupling information.

## 6. Causal locality and the strong-coupling end

For source and detector supports K_A and K_B, only

\[
 D=J^+(K_A)\cap J^-(K_B)
\]

can contribute to their retarded transfer.  Every source/detector center
has the same S0.  If an intermediate event has time u, causal propagation
from some source point and toward some detector point implies both

\[
 |S-S_0|\le a+u-s,\qquad |S-S_0|\le a+t-u.
\]

Adding them gives the conservative bound

\[
 \boxed{|S-S_0|\le a+T/2+\delta.}\tag{12}
\]

There is no added L/2 in this S bound because the separation L is along
X2, not along S.  Internal motion on T6 can only reduce the distance
available for motion in S, so (12) also bounds the full product-space
causal diamond.  The bound is conservative and need not be the exact
geometric supremum.

Consider two globally hyperbolic completions with the same field equation,
canonical bundle data and causal geometry on a common globally hyperbolic
neighborhood containing this diamond and the supports.  Require this
neighborhood to be causally compatible in both completions, so no external
shortcut supplies an additional source-to-detector path.  The restrictions
of their unique retarded Green operators then agree on these sources and
detectors.  For the wave operator this is the restriction/uniqueness
property of Green operators; apply the local Dirac differential factor
to obtain the first-order kernel.  See Bär, Ginoux and Pfäffle,
[arXiv:0806.1036](https://arxiv.org/html/0806.1036v1), sections 3.4--3.5,
especially Proposition 3.5.1.  The same conclusion follows from the
retarded resolvent identity: an insertion outside the connecting diamond
cannot be both reached from the source and propagate to the detector.

Thus changes at the strong-coupling end cannot change this free retarded
transfer when they lie outside the common causal diamond and the stated
causal assumptions hold.  No reflecting boundary is inserted at the edge
of a weak-coupling patch.  No claim is made about arbitrary completions
with different causal shortcuts, or about a nonlocal effective equation
whose corrections have not been bounded.

In the late endpoint,

\[
 g_{\max,D}\le
 \exp\!\left[\Phi_0+
       \frac{S_0+a+T/2+\delta}{2\ell_s}\right].
 \tag{13}
\]

One consistent scale choice is one coordinate unit calL=20 ell_s, S0=0
and Phi0=-80.  The packets then have radius 20 ell_s, pulse halfwidth
10 ell_s, separation 80 ell_s and delay 160 ell_s.  The whole diamond
lies below S=110 ell_s, yielding

\[
 g_{\max,D}\le e^{-25}=1.388795\times10^{-11}.
\]

These are selectable background/protocol parameters, not a construction
of a laboratory.  The canonical pulse amplitude is unchanged by the
common scale rescaling: B_d^2 scales as calL^d and the kernel as
calL^-d.  This rescaling does not supply the missing string-theoretic
correction bound discussed in section 5.

## 7. Two quantitative robustness budgets

### 7.1 Imperfect internal zero-mode preparation

Let P0 project on the constant internal mode and let u_A,u_B be normalized
internal source/detector profiles with

\[
 \|(1-P_0)u_A\|\le\epsilon_A,\qquad
 \|(1-P_0)u_B\|\le\epsilon_B.
\]

Calibrate the phases of their P0 components to agree.  The free endpoint
Hamiltonian is block diagonal in internal momentum.  Unitarity, spatial
L2 normalization, temporal L1 normalization and Cauchy-Schwarz give

\[
 |A_\perp|\le\epsilon_A\epsilon_B,\qquad
 c_0\ge\sqrt{1-\epsilon_A^2}\sqrt{1-\epsilon_B^2}.
 \tag{14}
\]

There are no cross terms between the zero and nonzero KK blocks.  If
either internal profile is exactly constant, the contamination vanishes.
This bound needs no sharp frequency window and allows arbitrary phases
or masses in the nonzero KK blocks.

This preparation requirement is material: a massive KK mode has an
interior retarded tail even with three large spatial dimensions.  A tail
from a generic source without internal control cannot by itself certify
dimension reduction.

### 7.2 A specified bounded local Hamiltonian perturbation

Suppose the actual canonical Hamiltonian differs by a Hermitian local
matrix multiplication V(t,x) with norm at most v_star on the relevant
diamond, with the same principal part and causal cones.  Extend it by a
bounded cutoff outside a common neighborhood; causal locality makes this
extension immaterial to the channel.  Duhamel's formula and unitarity give

\[
 \|U_V(t,s)-U_0(t,s)\|\le v_*|t-s|,
 \qquad
 |\delta A|\le\eta=v_*(T+2\delta).
 \tag{15}
\]

This also covers potentials that mix KK sectors, since the comparison is
to the block-diagonal free operator on the full normalized Hilbert space.
It does not automatically cover a changed principal symbol, an arbitrary
gauge choice, a non-Hermitian effective description or a nonlocal quantum
self-energy.  Those need their own controlled norm estimates.

For either endpoint allow the same upper error eta.  If A_min is the
positive lower bound in (6), the robust distinction is

\[
 |A_3^{\rm actual}|\le\epsilon_A\epsilon_B+\eta,
\]

\[
 \operatorname{Re}A_2^{\rm actual}\ge
 c_0 A_{\min}-\epsilon_A\epsilon_B-\eta.
 \tag{16}
\]

There is a strict gap whenever

\[
 c_0A_{\min}>2(\epsilon_A\epsilon_B+\eta).
 \tag{17}
\]

For epsilon_A=epsilon_B=0.02 and v_star=1e-5 per coordinate unit,

| Quantity | Certified bound |
|---|---:|
| KK amplitude error | 0.00040000 |
| Local-potential amplitude error | 0.00009000 |
| Initial absolute signal | at most 0.00049000 |
| Final real signal | at least 0.0024225992331 |
| Separation of the two certified intervals | at least 0.0019325992331 |

These are conditional tolerances that a corrected model must meet.  A
small numerical g_s is not itself a calculation establishing v_star for
the string theory.

## 8. Arbitrarily late repetition, and the state limitation

The HE9 endpoint metric and dilaton are stationary in T_late.  Translate
both pulse centers by any T0 while leaving their elapsed separation T,
spatial packets and S0 fixed.  Equation (12), the coupling bound (13),
and the response (1) are unchanged.  Hence the same finite-duration
response experiment can be repeated at arbitrarily late T0 in this
stationary free endpoint.  An experiment need not have a growing duration
in order to test the dimension at a later date.

This statement is deliberately narrower than causal isolation of an
observer's entire past.  The past cone of a worldline at fixed S0 grows
and can receive fields emitted earlier from the strong-coupling region.
Unknown incoming homogeneous solutions cancel from a source-induced
linear response, and the free CAR kernel is state independent.  But they
can change detector fluctuations and occupation, and in an interacting
theory they can alter the local background or self-energy.  Repetition
also presumes the weak probes and their apparatus can be prepared or
reset without cumulatively changing the specified background.

To promote this result to a state-controlled interacting measurement one
would need a prepared or otherwise controlled state, a finite noise
budget, backreaction control, and an estimate on the actual retarded
self-energy throughout every required translated diamond.  Causal
locality of a free kernel does not deliver those inputs.  Nor does
stationarity of the limiting endpoint prove a uniform late-time
convergence bound for the full null-tachyon transition.

## 9. T6 radions, fermionic IR, and the remaining quantum question

The source paper's normalizable NS mass shift implies that the torus
metric fluctuations inherited from those fields retain their tree-level
gap 1/(2 ell_s) at zero internal momentum.  A constant shift of a torus
radius is a change of background parameters.  On the full S line its
weighted norm contains

\[
 \int_{-\infty}^{\infty} dS\;e^{-2\Phi_0-S/\ell_s}
                   |\delta R|^2=\infty.
\]

It is therefore not a normalizable massless radion particle.  A localized
radion fluctuation instead obeys the shifted NS operator.  This explains
why a family of spectator radii does not contradict the normalizable
tree-level spectral gap.  It does not calculate the quantum radius
potential, nor choose a dynamical stabilized radius.

It would also be incorrect to assert that the lowest fermion can simply
acquire an arbitrary nine-dimensional scalar mass because the endpoint
has no supersymmetry.  Section 5.1 of the source paper gives the stronger
algebraic statement: for a single 8+1-dimensional Majorana field, C and
C Gamma^m are symmetric, and the corresponding identical-field scalar
and dilaton-gradient mass bilinears vanish by Fermi statistics.  After
compactification one must check the full internal/flavor and residual
symmetry structure of any proposed lower-dimensional correction.  That
calculation has not been replaced here by a claim of either protection
or mass generation.

A simple IR check also gives no automatic obstruction: the massless
zero-mode contribution to the three-spacetime-dimensional free vacuum
proper-time integral has its large-s behavior proportional to

\[
 \int_{s_0}^{\infty}\frac{ds}{s}(4\pi s)^{-3/2}
   =\frac{2}{3(4\pi)^{3/2}}s_0^{-3/2}<\infty.
\]

This only checks that particular one-loop vacuum IR tail.  It does not
bound interacting self-energies, multi-loop diagrams, the strong-coupling
end or secular changes of a state.  Likewise, after locally integrating
out a genuinely gapped bosonic field, a finite four-fermion coupling has
negative mass dimension in 2+1 dimensions and is perturbatively irrelevant
at the free IR fixed point; that elementary power counting does not
exclude a nonperturbative condensate or establish the needed coefficient.

A concrete missing calculation can be specified.  Let rho_i=log R_i,
and write a local reduced kinetic term with positive matrix K_ij and a
genus-one radius potential U1(rho):

\[
 S_0=-\frac12\int d^3x\sqrt{-g}\,e^{-2\Phi}
               K_{ij}\partial\rho_i\partial\rho_j+\cdots,
 \qquad
 S_1=-\int d^3x\sqrt{-g}\,U_1(\rho)+\cdots.
\]

At constant K, a one-loop tadpole enters the linearized radius equation
as e^(2 Phi) K^(-1) grad U1.  In the canonically normalized local
fluctuation, the potential Hessian contribution is

\[
 \delta M^2_{\rm loc}
   =e^{2\Phi}K^{-1/2}(\nabla_\rho^2U_1)K^{-1/2},
 \tag{18}
\]

before further terms associated with shifting a nonstationary background.
Equation (18) specifies what would have to be bounded against the tree
gap.  It is not an evaluation of U1 or a proof that a stationary corrected
solution exists.  On the fermionic side one needs the retarded
self-energy Sigma_R and an applicable bound on the smeared resolvent
correction G_R Sigma_R G_R, or a justified local reduction satisfying
(15).  Neither U1, its Hessian, nor Sigma_R is calculated in this round.

## 10. Reproduction and interpretation

Run from the repository root:

```bash
python -m experiments.local_dimension_probe
python -m unittest validation.test_local_dimension_probe -v
python -m validation.audit_local_dimension_probe
```

The five tables contain 47 rows:

| File | Rows | Purpose |
|---|---:|---|
| `results/local_probe_signals.csv` | 10 | Five delays in both endpoint dimensions, analytic interval and independent representations |
| `results/local_probe_fourier.csv` | 10 | Five cutoffs in both dimensions with rigorous tail envelopes |
| `results/local_probe_position.csv` | 4 | Positive position quadrature refinement against the Fourier value |
| `results/local_probe_budgets.csv` | 18 | KK leakage and bounded local-potential tolerances, including failing cases |
| `results/local_probe_diamonds.csv` | 5 | Time-translated experiments with identical weak-coupling diamonds |

Eight unit tests check normalization, transform identities, derivative
constants, the support distinction, scale dependence, KK block bounds,
noncommuting Duhamel bounds, and the geometric coupling envelope.  The
independent audit imports neither solver nor generator, uses different
quadratures, checks every CSV row and verifies LF line endings.  Of the
18 displayed conditional error budgets, 11 preserve strict signal
separation; the others are intentionally retained to show where this
certificate ceases to decide.

The advance is a concrete finite-region, finite-duration target-space
signal with an analytic positive certificate and explicit robustness
tolerances.  Its persistence is exact for repeated experiments in the
stationary free endpoint.  The finite-transition target propagator,
controlled interacting state and quantum-corrected persistence remain
separate necessary work.
