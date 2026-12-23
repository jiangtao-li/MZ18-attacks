
# Hessian attacks on the Ma–Zhandry multilinear map


A *multilinear map* lets anyone add and multiply hidden values up to a fixed degree and then test whether the result is zero. Such maps would give multiparty key exchange and obfuscation, but finding a secure one has proved hard. *Zeroizing* and *annihilation* attacks broke the main candidates built on GGH13 and CLT13, by collecting the numbers that successful zero tests reveal and finding relations among them.

Ma and Zhandry’s map (MZ18, TCC 2018) was designed to stop these attacks by controlling which computations can reach zero at all. In 2025 Montgomery and Patranabis reported that, to their knowledge, it was the only published candidate still unbroken, and they use it to instantiate a weak PRF for obfuscation. MZ18 proves security in its own idealized games under an assumption called *VBPUA*: roughly, that the outputs of a matrix program reading one input vector many times satisfy no low-degree polynomial relation. Ma and Zhandry note that the assumption is less justified than its predecessors, and that a long input vector might make it easier to attack. Yet a long vector is exactly what the construction needs, because rerandomizing an encoding takes a large public pool of encodings to combine.

We show that this pool is what breaks the map. Our attacks run in polynomial time and use only legal zero tests. They win MZ18’s plain annihilation game with certainty whenever the pool is at least as large as the construction already requires, and they win its weak CLT13 game with overwhelming probability once the pool passes a threshold that MZ18’s own unoptimized estimate exceeds. The same identity refutes VBPUA over the rationals unconditionally in this regime. Under further conditions on sampling and integer sizes, the zero-test values also reveal the prime factors of the CLT13 modulus.

The attacks are polynomial but not practical. For MZ18’s unoptimized four-input example they need about 2^58 queries to win the weak game and about 8 × 10^25 to factor. We do not attack Optimization 2’s reduced pools, and we give no distinguisher for Montgomery and Patranabis’s weak PRF or their obfuscator.

## Many coefficients, a fixed rank

An attacker who combines *k* public encodings chooses *k* coefficients *x*. Inside one CRT slot, the computation reads the same *x* at each of ℓ layers of a width-*w* matrix program, so it is a polynomial of degree ℓ in *x*. But it factors through one fixed chain of matrices, *y*₁ *Y*₂ ⋯ *Y*ℓ₋₁ *y*ℓ, whose size has nothing to do with *k*.

So however long the pool, the matrix of second derivatives in *x*, the *Hessian*, never has rank above that of the chain. We compute this rank exactly: *h* = ℓ + 2(*w* − 1)(ℓ − 1). Once *k* exceeds *h*, every principal minor of order *h* + 1 vanishes. The crude bound from the chain’s size, 2*w* + (ℓ − 2)*w*², would already be independent of *k*; the exact rank puts the threshold within the construction’s own regime *k* ≥ *w*²ℓ.

## Making the relation legal

A vanishing minor is an attack only if its entries are values the attacker is allowed to see. Each entry is a second derivative, and interpolating on a small simplex of inputs produces it from at most (ℓ+2 choose 2) admissible evaluations. A simple specialization shows that these entries are linearly independent as formal polynomials, and Berkowitz’s division-free algorithm computes the determinant with a small circuit. Together these give a counterexample to VBPUA.

The same derivatives can be asked of the zero-test oracle directly. Each is a sum of ℓ(ℓ − 1) full products that respect MZ18’s order and consistency rules. No single product need encode zero, but the whole sum does, so each is a legal successful query. The determinant of the returned values is a nonzero relation, which is what the plain game asks for.

## Several slots at once

In the weak CLT13 game a zero test returns a weighted sum over *n* CRT slots, so the aggregate Hessian can have rank up to *nh*. We take *nh* + 1 inputs and keep one column formal while fixing the rest. The resulting determinant still vanishes on true values, but it remains a nonzero polynomial in one slot’s variables, so MZ18’s own entropy bound applies to it. At MZ18’s example (four inputs, ℓ = 13, *w* = 99, *n* = 332,800) this needs about 2^29.6 encodings at one level, well below MZ18’s own estimate of 2^43 original encodings per level.

## From a relation to the factors

To factor we need the numbers, not just a relation. The kernel of the aggregate Hessian is common to every slot. Third derivatives contracted with two kernel directions give operators that keep each slot’s part separate. A short identity, obtained by differentiating a vanishing Schur complement, removes the cross-slot terms. Powers of these operators pick out two images at the ends of the chain, and comparing them gives a map whose eigenvalues differ from slot to slot. Following Coron and Pereira’s spectral separation, each factor of its characteristic polynomial isolates one slot, and an entrywise gcd with the modulus reveals the product of the other primes.

Every step is checked from public data, and the recovered primes are verified by multiplication. The method succeeds with high probability when the zero-test values are exact integers below the zero-test bound and the encoding noise is spread out enough, for instance independent scalar noise added after Kilian randomization. Collecting the third derivatives costs about (*nh*)³ queries.



## Materials

This local bundle contains:

- [`paper/mz18-full-mps.pdf`](paper/mz18-full-mps.pdf): the full manuscript.
- [`public-algebra-checks/`](public-algebra-checks/): two standalone exact-arithmetic checks for simplex interpolation and a finite-set projection bound. This is a selected subset of the manuscript's verification code.

