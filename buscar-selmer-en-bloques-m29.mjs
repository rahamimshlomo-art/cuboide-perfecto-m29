import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { auditPrimeCertificates } from "./auditar-factores-fibra-m17.mjs";
import { prepareNormCover } from "./auditar-conicas-uniformes-norma.mjs";
import { parametersForNormIndex } from "./certificar-factor-isogenia-m23.mjs";
import { inverse, jacobiBit } from "./calcular-cassels-fibra-m23.mjs";
import { pairingBit } from "./certificar-cassels-residual-m29.mjs";
import { peelRows } from "./descenso-completo-fibra-m17.mjs";
import { mod, squareRootFloor } from "./cribar-orbita.mjs";

const { a, b, P, J, H, T, U, coverClasses, rootTwoAtNegativeNode } = prepareNormCover(29);
const { point: [[X, Z]] } = parametersForNormIndex(29);
const factorization = JSON.parse(readFileSync(new URL("./factores-base-m29.json", import.meta.url), "utf8"));
const A = BigInt(factorization.residual.a);
const B = BigInt(factorization.residual["3b+a"]);
assert(squareRootFloor(A) ** 2n !== A && squareRootFloor(B) ** 2n !== B);
const expected = { a, b, "b-a": 2n * P, "b+a": 2n * J, "3b+a": 2n * H, "3b-a": 2n * T };
for (const [label, entries] of Object.entries(factorization.factors)) {
  assert.equal(entries.reduce((n, [p, e]) => n * BigInt(p) ** BigInt(e), BigInt(factorization.residual[label] ?? 1)),
    expected[label]);
}
const primes = [...new Set(Object.values(factorization.factors).flat().map(([p]) => BigInt(p)))];
auditPrimeCertificates(primes, new Map(Object.entries(factorization.pocklington).map(([p, entries]) =>
  [BigInt(p), entries.map(BigInt)])));
const gcd = (x, y) => y === 0n ? (x < 0n ? -x : x) : gcd(y, x % y);
assert(primes.every(p => gcd(p, A * B) === 1n));
assert.equal(gcd(A, B), 1n);

function rationalRootMod(numerator, denominator, modulus) {
  const divisor = gcd(numerator, denominator);
  const rootN = squareRootFloor(numerator / divisor);
  const rootD = squareRootFloor(denominator / divisor);
  assert.equal(rootN * rootN, numerator / divisor);
  assert.equal(rootD * rootD, denominator / divisor);
  return mod(rootN * inverse(rootD, modulus), modulus);
}

const xAtA = mod(X * inverse(Z, A), A);
assert.equal(mod(xAtA * xAtA - 80n * xAtA + 32n, A), 0n);
const sqrtTwoFromX = mod((xAtA - 40n) * inverse(28n, A), A);
assert.equal(mod(sqrtTwoFromX * sqrtTwoFromX - 2n, A), 0n);
const sqrtXPlusTwo = rationalRootMod(X + 2n * Z, Z, A);
const sqrtSevenAtA = mod(sqrtXPlusTwo * inverse(sqrtTwoFromX * (1n + sqrtTwoFromX), A), A);
assert.equal(mod(sqrtSevenAtA * sqrtSevenAtA - 7n, A), 0n);
const sqrtMinusOneAtH = mod(U * inverse(2n * b * b, B), B);
assert.equal(mod(sqrtMinusOneAtH * sqrtMinusOneAtH + 1n, B), 0n);
assert.equal(mod(rootTwoAtNegativeNode * rootTwoAtNegativeNode - 2n, B), 0n);

function valuation(value, p) {
  assert.notEqual(value, 0n);
  let depth = 0;
  while (value % p === 0n) {
    value /= p;
    depth++;
  }
  return depth;
}

const roots = [0n, -4n * P ** 3n * H, -4n * J ** 3n * T];
const pairs = [[0, 1], [0, 2], [1, 2]];
const sites = primes.filter(p => p !== 2n).map(p => {
  const collisions = pairs.filter(([i, j]) => (roots[i] - roots[j]) % p === 0n);
  assert.equal(collisions.length, 1);
  const [[i, j]] = collisions;
  const separate = 3 - i - j;
  return { p, pair: collisions[0], separate, depth: valuation(roots[i] - roots[j], p),
    nonsplit: jacobiBit(roots[i] - roots[separate], p) };
});
const columns = [{ p: -1n, pair: [0, 1] }, { p: 2n, pair: [0, 2] }, ...sites,
  { p: A, pair: [1, 2] }, { p: B, pair: [0, 1] }];
const pack = fn => columns.reduce((mask, item, i) => mask | (BigInt(fn(item)) << BigInt(i)), 0n);
const localRows = sites.map(({ p, depth, separate, nonsplit }) => {
  const active = pack(item => Number(item.p === p));
  if (nonsplit && depth % 2 === 0) return active;
  const separateRow = pack(item => item.p !== p && item.pair.includes(separate) ? jacobiBit(item.p, p) : 0);
  return separateRow ^ (nonsplit ? active : 0n);
});
localRows.push(pack(item => item.pair.includes(1) ? Number(mod(item.p, 4n) === 3n) : 0));
localRows.push(pack(item => item.pair.includes(1) ? Number(![1n, 7n].includes(mod(item.p, 8n))) : 0));
const aggregated = [[A, 0, -3n], [B, 2, 3n]].map(([n, coordinate, factor]) =>
  pack(item => item.p === n ? jacobiBit(factor, n) : item.pair.includes(coordinate) ? jacobiBit(item.p, n) : 0));
const { rank, basis } = peelRows([...localRows, ...aggregated], columns.length);
assert(basis.length < 18);

function squareRootRatio(value, modulus) {
  let [large, small] = [modulus, mod(value, modulus)];
  let [oldCoefficient, coefficient] = [0n, 1n];
  while (small > 0n) {
    if (coefficient > 0n) {
      const x = squareRootFloor(small);
      if (x * x === small) {
        const y = squareRootFloor(coefficient);
        if (y * y === coefficient && gcd(y, modulus) === 1n) {
          const root = mod(x * inverse(y, modulus), modulus);
          assert.equal(mod(root * root - value, modulus), 0n);
          return root;
        }
      }
    }
    const quotient = large / small;
    [large, small] = [small, large - quotient * small];
    [oldCoefficient, coefficient] = [coefficient, oldCoefficient - quotient * coefficient];
  }
  return null;
}

function squareWitness(value, modulus, multipliers) {
  for (const rootMultiplier of multipliers) {
    const inverseMultiplier = inverse(rootMultiplier, modulus);
    const root = squareRootRatio(value * inverseMultiplier * inverseMultiplier, modulus);
    if (root === null) continue;
    const result = mod(root * rootMultiplier, modulus);
    assert.equal(mod(result * result - value, modulus), 0n);
    return result;
  }
  return null;
}

function exactSquare(value) {
  if (value <= 0n) return false;
  const root = squareRootFloor(value);
  return root * root === value;
}

const [, mi, ma] = roots;
const generators = [coverClasses, [2n, 1n, 2n], [mi * ma, -mi, -ma],
  [mi, mi * (mi - ma), mi - ma]];
const product = (left, right) => left.map((entry, i) => entry * right[i]);
const genericClasses = generators.reduce((list, entry) => list.concat(list.map(t => product(entry, t))), [[1n, 1n, 1n]]);
const inGenericSpan = tuple => genericClasses.some(candidate => product(tuple, candidate).every(exactSquare));
const sameCoset = (left, right) => inGenericSpan(product(left, right));
const baseAtA = [1n, sqrtTwoFromX, sqrtSevenAtA, sqrtTwoFromX * sqrtSevenAtA];
const baseAtH = [1n, sqrtMinusOneAtH, rootTwoAtNegativeNode, sqrtMinusOneAtH * rootTwoAtNegativeNode];
const certified = [];
const pending = [];
for (let selector = 0; selector < (1 << basis.length); selector++) {
  const mask = basis.reduce((result, row, i) => (selector >> i) & 1 ? result ^ row : result, 0n);
  const selected = columns.filter((_, i) => (mask >> BigInt(i)) & 1n);
  const classes = selected.reduce((tuple, { p, pair }) => tuple.map((n, i) => pair.includes(i) ? n * p : n), [1n, 1n, 1n]);
  const targetA = classes[0] * (selected.some(({ p }) => p === A) ? -3n : 1n);
  const targetH = classes[2] * (selected.some(({ p }) => p === B) ? 3n : 1n);
  const atA = squareWitness(targetA, A, baseAtA);
  const atH = squareWitness(targetH, B, baseAtH);
  const known = inGenericSpan(classes);
  const obstruction = pairingBit(classes);
  if (known) assert.equal(obstruction, 0);
  if ((atA !== null && atH !== null) || known) certified.push({ classes, known, atA, atH, obstruction });
  else pending.push({ classes, atA, atH, obstruction });
}
assert.equal(certified.filter(({ known }) => known).length, genericClasses.length);
const height = classes => classes.reduce((digits, n) => digits + String(n).length, 0);
const cosets = [];
for (const item of pending.toSorted((u, v) => height(u.classes) - height(v.classes))) {
  const previous = cosets.find(coset => sameCoset(coset.classes, item.classes));
  if (previous) {
    assert.equal(previous.obstruction, item.obstruction);
    previous.size++;
  } else cosets.push({ classes: item.classes, obstruction: item.obstruction, size: 1 });
}
const excludedFromRationalKummer = [...certified, ...pending].filter(item => item.obstruction !== 0).length;
assert.equal(excludedFromRationalKummer, 32);
const firstPole = 68274209n;
const firstNumerator = 2753n;
assert.equal(jacobiBit(3n, firstPole), 1);
assert.equal(jacobiBit(3n, firstNumerator), 1);
assert.equal(valuation(b, firstPole), 1);
assert.equal(valuation(a, firstNumerator), 1);
const casselsKernel = [...certified, ...pending].filter(item => item.obstruction === 0);
const afterPole = casselsKernel.filter(({ classes }) => valuation(classes[1], firstPole) % 2 === 0);
const afterNumerator = afterPole.filter(({ classes }) => valuation(classes[1], firstNumerator) % 2 === 0);
assert.equal(afterPole.length, 16);
assert.equal(afterNumerator.length, 8);
assert(afterNumerator.every(({ classes }) => classes[0] > 0n));
const report = { columns: columns.length, knownRows: localRows.length, rank,
  dimensionWithAggregateSymbols: basis.length, found: certified.length,
  genericClasses: certified.filter(({ known }) => known).length,
  newClasses: certified.filter(({ known }) => !known), pending: pending.length,
  excludedFromRationalKummer, cosets, sqrtSevenAtA,
  wholeOrEmptyCuboidProfiles: { afterCassels: casselsKernel.length, afterPole: afterPole.length,
    afterNumerator: afterNumerator.length, negative: 0 },
  ...(process.argv.includes("--detalles") ? { certified, unverified: pending } : {}) };
console.log(JSON.stringify(report, (_, value) => typeof value === "bigint" ? String(value) : value));
