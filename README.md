# The slow drift of the inner horizon of a charged black hole in semiclassical gravity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A charged black hole has an inner horizon, at which the trapped region ends. Quantum fields send an energy flux through it. How far, and how fast, does this move the horizon? One finds two pictures in the literature: an outward motion that is exponential in time, and a numerical solution in which no exponential motion is seen.

## The results
**A model** (spherical Einstein–Maxwell equations with N massless fields without back-scattering, solved together; ε = ħN/12π):

1. **The motion is slow (Theorem 1, Corollary 2).** The inner apparent horizon follows the inner horizon of the slowly evaporating hole. Without cosmological constant, and with the fluxes that one expects long after a collapse, r² changes by (ε/2) κ₊²/κ₋ per unit of advanced time v, with the surface gravities at that time. This holds for times up to a constant times r₋³/ε.
2. **Why an exponential was found (Proposition 3).** The growing term is there if the component T_vv of the classical stress tensor (Eddington–Finkelstein coordinates) is held fixed when the metric changes. For an electric field it cancels exactly. What grows exponentially is the label of the light ray that is just leaving the trapped region.
3. **Static holes (Theorem 4).** For every Reissner–Nordström hole, also with a cosmological constant of either sign, and the thermal state: the area radius r has a minimum close to the old inner horizon. Then the solution ends at a null singularity at the old place, with r = ∞. Without cosmological constant this happens within 0.33 √N Planck times, whatever the mass.

**Four dimensions** (free scalar field with mass, positive cosmological constant, spherical symmetry, a metric that stays close to a static hole):

4. **The flux keeps its value (Theorem 5, Corollary 6)** down to a distance |V| of the order ħ ln³(1/ħ) from the inner horizon, also if the metric contains the logarithms that the back-reaction produces. So, without classical flux, the back-reaction changes r² by a fixed number of Planck areas for each factor e in |V|. For a sample hole of ten solar masses this is about fifty in all, while the tidal force grows almost to the Planck scale.
5. **Against a classical flux e^(−2gv) (Proposition 7):** the quantum flux takes over within this range if g > κ₋/2. For smaller g a comparison of the two numbers puts the change outside the range. With other measures of "Planckian" the number 1/2 changes.

## What was known
- **The exponential motion**, as an initial tendency and an extrapolation: Carlos Barceló, Valentin Boyanov, Raúl Carballo-Rubio and Luis Garay ([2011.07331](https://arxiv.org/abs/2011.07331), [2203.13539](https://arxiv.org/abs/2203.13539)). They state the assumption on the classical matter. Their linear term at early times agrees with ours, with the same constant.
- **The numerical solution without exponential motion, and the anti-trapped region behind the inner horizon:** Valentin Boyanov, David Hilditch and Artur Semião ([2506.04845](https://arxiv.org/abs/2506.04845)). An explanation of the anti-trapped region: Julio Arrechea, Stefano Liberati and Massimiliano Spadafora ([2608.03538](https://arxiv.org/abs/2608.03538)).
- **The formula near the inner horizon for given fluxes:** Amos Ori and Noa Zilberman (unpublished), printed and tested by Gil Arad ([2509.04385](https://arxiv.org/abs/2509.04385)).
- **Static solutions outside the hole** with a minimum of r and a singular end: Alessandro Fabbri and others ([hep-th/0512167](https://arxiv.org/abs/hep-th/0512167)) for Schwarzschild; Arrechea, Barceló, Carballo-Rubio and Garay ([2102.03544](https://arxiv.org/abs/2102.03544)) for charged holes, who also announced a study of the inner horizon in the thermal state. We did not find it in print.
- **The flux on a fixed hole:** Stefan Hollands, Robert Wald and Jochen Zahn ([1912.06047](https://arxiv.org/abs/1912.06047)); in the model used here also Damien Easson ([2511.05656](https://arxiv.org/abs/2511.05656)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- That solutions of the semiclassical equation in four dimensions exist. Results 4 and 5 say what a solution looks like that stays close to a static hole.
- Anything about distances much smaller than ħ. There the equation is not under control.
- That the model describes nature. It leaves out most waves and the trace anomaly of four dimensions.
- That a collapse leads to the data from which Theorem 1 starts. This is only tested numerically.
- The moment when the inner and the outer horizon meet, and rotating holes.
- What takes the place of the inner horizon in nature.

Result 4 uses the proofs of our earlier preprint [quantavane-inner-horizon-back-reaction](https://github.com/arhancanli/quantavane-inner-horizon-back-reaction).

## Program
The proofs are by hand. `programs/check_inner_horizon.py` (numpy; less than a minute) tests formulas and numbers, not the estimates: the algebra of Proposition 3; ten static holes; and a numerical solution of the full equations for a hole formed by a collapsing shell, for two holes. The measured rates divided by the predicted ones are 0.996 and 0.998 (first phase), 1.0004 (second phase) and 1.0000 (outer horizon). Each part has controls, wrong variants that have to be rejected.

Python 3.9 or newer.

    cd programs
    pip install numpy
    ./run_and_check.sh python3 check_inner_horizon.py

It ends with the line `RESULT ALL CHECKS PASSED`.

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
