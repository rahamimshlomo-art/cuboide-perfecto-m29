# Two results from the perfect cuboid investigation, fiber m = 29

**Shlomo Rahamim** (`@rahamimshlomo-art`) initiated and leads the investigation. **ChatGPT 6.2 Sol (Codex)** carried out the mathematical derivations, programming, computations, and writing.

## Results

- An explicit genus-one quartic has points over the real numbers and every p-adic field, and has no rational point. The Cassels pairing rules out all four possible classes of a rational point. [Proof](hasse-en-isogenia-mas-m29.tex) · [Descent data and local points](datos-descenso-m29.tex)
- A division polynomial of degree 420 and an affine division polynomial of degree 841 are irreducible over the number field specified in the proof. The certificate uses two reductions over finite fields and checks that the integer cofactors divide the relevant polynomial values. [Proof](irreducibilidad-division-prima-m29.tex)

The perfect cuboid problem and the analysis of the full fiber remain open.

## Verification

Run the following from the repository root with Node.js 22 or later.

```sh
node certificar-hasse-isogenia-mas-m29.mjs
node certificar-irreducibilidad-division-m29.mjs
```

The Hasse verifier checks the descent calculation, including the binary matrix of rank 25 and the four possible rational lift classes. Its output includes `"casselsBits":[1,1,1,1]`, which records a negative Cassels pairing sign in each class. Add `--details` to print the quartic coefficients and the scalar basis. The accompanying JavaScript modules and JSON files supply exact arithmetic and factorization data. The Hasse appendix gives the curve data, the criterion at nodal primes, and the local points used in the descent.

The standalone irreducibility verifier uses `BigInt` to check point counts, Frobenius powers, and exact divisibility. Both verifiers run with Node.js and the files in this repository.
