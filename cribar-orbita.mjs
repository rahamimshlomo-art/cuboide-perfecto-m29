import assert from 'node:assert/strict';

function oddPrimesUpTo(limit) {
  const composite = new Uint8Array(limit + 1);
  const primes = [];
  for (let candidate = 3; candidate <= limit; candidate += 2) {
    if (composite[candidate]) continue;
    primes.push(BigInt(candidate));
    for (let multiple = candidate * candidate; multiple <= limit; multiple += 2 * candidate) {
      composite[multiple] = 1;
    }
  }
  return primes;
}

function mod(value, prime) {
  return (value % prime + prime) % prime;
}

function powerMod(base, exponent, prime) {
  let value = 1n;
  while (exponent > 0n) {
    if (exponent % 2n === 1n) value = value * base % prime;
    base = base * base % prime;
    exponent /= 2n;
  }
  return value;
}

function homogeneousValue(poly, H, J, prime) {
  let value = poly.at(-1);
  let powerJ = J;
  for (let i = poly.length - 2; i >= 0; --i) {
    value = (value * H + poly[i] * powerJ) % prime;
    powerJ = powerJ * J % prime;
  }
  return value;
}

function passesEuler(factors, numerator, denominator, prime) {
  return factors.every(poly => {
    const value = homogeneousValue(poly, numerator, denominator, prime);
    return value === 0n || powerMod(value, (prime - 1n) / 2n, prime) === 1n;
  });
}

function passesResidues(factors, numerator, denominator, prime, squares) {
  // When the denominator is nonzero, the power used for homogenization is a square.
  const ratio = denominator === 0n ? 0n : numerator * powerMod(denominator, prime - 2n, prime) % prime;
  return factors.every(poly => {
    const value = denominator === 0n
      ? poly.at(-1) * powerMod(numerator, BigInt(poly.length - 1), prime) % prime
      : poly.reduceRight((result, coefficient) => (result * ratio + coefficient) % prime, 0n);
    return squares.has(value);
  });
}

function squareRootFloor(value) {
  if (value < 2n) return value;
  let estimate = 1n << ((BigInt(value.toString(2).length) + 1n) / 2n);
  for (;;) {
    const next = (estimate + value / estimate) / 2n;
    if (next >= estimate) return estimate;
    estimate = next;
  }
}

function scanSquareConditions(bound, originalFactors, splitFactors, exceptionalPrimes) {
  const testedPrimes = oddPrimesUpTo(bound);
  const forcedH = [];

  for (const prime of testedPrimes) {
    const squares = new Set();
    for (let value = 0n; value < prime; ++value) squares.add(value * value % prime);
    const reduce = factors => factors.map(poly => poly.map(coefficient => mod(coefficient, prime)));
    const original = reduce(originalFactors);
    const split = reduce(splitFactors);

    // At [1:0], H=A=0 and J=W=1, so all eight conditions hold.
    for (const factors of [original, split]) {
      assert(passesEuler(factors, 0n, 1n, prime));
      assert(passesResidues(factors, 0n, 1n, prime, squares));
    }
    let nonzeroHSurvivors = 0;
    for (let ratio = 0n; ratio < prime; ++ratio) {
      const A = 2n * ratio % prime;
      const B = mod(ratio * ratio - 1n, prime);
      const W = (ratio * ratio + 1n) % prime;
      const H = A * W % prime;
      const J = B * B % prime;

      // At an exceptional prime its square divides J.
      // The leading term in H has valuation one, and the remaining terms have valuation at least two.
      if (J === 0n && (exceptionalPrimes.includes(prime))) continue;

      // The scaling power in each group is a square, since J=B² or the degree is even.
      const viaResidues = passesResidues(original, H, J, prime, squares) &&
        passesResidues(split, A, W, prime, squares);
      const viaEuler = passesEuler(original, H, J, prime) && passesEuler(split, A, W, prime);
      assert.equal(viaResidues, viaEuler, `Mismatch modulo ${prime} at [${ratio}:1]`);
      if (H === 0n) assert(viaEuler);
      if (viaEuler && H !== 0n) ++nonzeroHSurvivors;
    }
    if (nonzeroHSurvivors === 0) forcedH.push(prime);
  }
  return { testedPrimes, forcedH };
}

export { mod, powerMod, squareRootFloor, scanSquareConditions };
