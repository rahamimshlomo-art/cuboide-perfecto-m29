import assert from "node:assert/strict";

function mod(n, p) {
  const r = n % p;
  return r < 0n ? r + p : r;
}

function powerMod(base, exponent, p) {
  let power = mod(base, p);
  let result = 1n;
  while (exponent > 0n) {
    if (exponent % 2n === 1n) result = result * power % p;
    power = power * power % p;
    exponent /= 2n;
  }
  return result;
}

function primeAndSplit(p, i, seven, onePlusI) {
  for (let d = 2n; d * d <= p; d++) assert.notEqual(p % d, 0n);
  assert.equal(p % 16n, 1n);
  assert.equal(mod(i * i, p), p - 1n);
  assert.equal(mod(seven * seven, p), 7n);
  assert.equal(mod(onePlusI * onePlusI, p), i + 1n);
}

function pointCount(p) {
  const squares = new Set();
  for (let y = 1n; y <= (p - 1n) / 2n; y++) squares.add(mod(y * y, p));
  let count = p + 1n;
  for (let x = 0n; x < p; x++) {
    const radicand = mod(x * (x + 2n) * (x + 16n), p);
    if (radicand !== 0n) count += squares.has(radicand) ? 1n : -1n;
  }
  return count;
}

function pointMultiply(p, k, P) {
  function add(A, B) {
    if (A === null) return B;
    if (B === null) return A;
    const [x, y] = A;
    const [u, v] = B;
    if (x === u && mod(y + v, p) === 0n) return null;
    const quot = (a, b) => mod(a * powerMod(mod(b, p), p - 2n, p), p);
    const slope = x === u ? quot(3n * x * x + 36n * x + 32n, 2n * y) : quot(v - y, u - x);
    const z = mod(slope * slope - 18n - x - u, p);
    return [z, mod(slope * (x - z) - y, p)];
  }
  let result = null;
  for (; k > 0n; k /= 2n) {
    if (k % 2n === 1n) result = add(result, P);
    if (k >= 2n) P = add(P, P);
  }
  return result;
}

function primitiveFrobenius() {
  const p = 2689n;
  primeAndSplit(p, 1142n, 1028n, 190n);
  const count = pointCount(p);
  const trace = p + 1n - count;
  assert.equal(count, 2736n);
  assert.equal(trace, -46n);

  const ell = 29n;
  const residue = x => mod(x, ell);
  const discriminant = residue(trace * trace - 4n * p);
  assert.equal(powerMod(discriminant, 14n, ell), ell - 1n);
  // Multiply in F_29[z]/(z^2 - trace*z + p).
  const multiply = ([a, b], [c, d]) => [residue(a * c - p * b * d), residue(a * d + b * c + trace * b * d)];
  function zPower(k) {
    let factor = [0n, 1n];
    let result = [1n, 0n];
    for (; k > 0n; k /= 2n) {
      if (k % 2n === 1n) result = multiply(result, factor);
      if (k >= 2n) factor = multiply(factor, factor);
    }
    return result;
  }
  assert.deepEqual(zPower(840n), [1n, 0n]);
  const properPowerValues = [420n, 280n, 168n, 120n].map(zPower);
  assert.deepEqual(properPowerValues, [[28n, 0n], [12n, 10n], [18n, 24n], [7n, 0n]]);
  return { p, count, trace, discriminant, properPowerValues };
}

function fixedPointFreeFrobenius() {
  const p = 8369n;
  const i = 666n;
  primeAndSplit(p, i, 3052n, 621n);
  const count = pointCount(p);
  assert.equal(count, 8352n);
  assert.equal(count, 29n * 288n);
  const P = [mod(-18n, p), mod(-24n * i, p)];
  assert.equal(mod(P[0] * (P[0] + 2n) * (P[0] + 16n) - P[1] ** 2n, p), 0n);
  const obstruction = pointMultiply(p, 288n, P);
  assert.deepEqual(obstruction, [7396n, 4621n]);
  return { p, count, P, obstruction };
}

function divisionValues(x, y) {
  const twoY = 2n * y;
  const seed = [0n, 1n, twoY, 3n * x ** 4n + 72n * x ** 3n + 192n * x ** 2n - 1024n,
    twoY * (2n * x ** 6n + 72n * x ** 5n + 320n * x ** 4n - 10240n * x ** 2n - 73728n * x - 65536n)];
  function psi(index) {
    const known = seed[index];
    if (known !== undefined) return known;
    const j = Math.floor(index / 2);
    if (index % 2 === 1) {
      seed[index] = psi(j + 2) * psi(j) ** 3n - psi(j - 1) * psi(j + 1) ** 3n;
    } else {
      const numerator = psi(j) * (psi(j + 2) * psi(j - 1) ** 2n - psi(j - 2) * psi(j + 1) ** 2n);
      assert.equal(numerator % twoY, 0n);
      seed[index] = numerator / twoY;
    }
    return seed[index];
  }
  return { psi, phi: index => x * psi(index) ** 2n - psi(index - 1) * psi(index + 1) };
}

function testCofactors() {
  const C_a = 277127750732621358353834316095485654956755261203667012052101164041759082783559677309846010986167447895376639n;
  const C_H = 165172789807557224862799460785606346421145789024202674010281554229991239847650857750649174785322407859601n;
  const { psi, phi } = divisionValues(2n, 12n);
  assert.equal(divisionValues(16n, -96n).psi(29) % C_a, 0n);
  assert.equal((phi(29) + 18n * psi(29) ** 2n) % C_H, 0n);
  return { degreeTorsion: 420, degreeFixedPoint: 841 };
}

const report = { primitive: primitiveFrobenius(), affine: fixedPointFreeFrobenius(), values: testCofactors() };
console.log(JSON.stringify(report, (_, value) => typeof value === "bigint" ? String(value) : value));
