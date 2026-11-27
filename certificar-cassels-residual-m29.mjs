import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";
import { auditPrimeCertificates } from "./auditar-factores-fibra-m17.mjs";
import { prepareNormCover } from "./auditar-conicas-uniformes-norma.mjs";
import { casselsTangentCoefficients, fixedCasselsKnownPlaces, inverse, jacobiBit } from "./calcular-cassels-fibra-m23.mjs";
import { mod } from "./cribar-orbita.mjs";

const abs = n => n < 0n ? -n : n;
const gcd = (x, y) => y === 0n ? abs(x) : gcd(y, x % y);
const evaluate = (row, point) => row.reduce((value, coefficient, i) => value + coefficient * point[i], 0n);

function liftRootToSquareModulus(root, value, modulus) {
  const difference = value - root * root;
  assert.equal(difference % modulus, 0n);
  const lifted = root + modulus * mod((difference / modulus) * inverse(2n * root, modulus), modulus);
  assert.equal(mod(lifted * lifted - value, modulus * modulus), 0n);
  return lifted;
}

function residualTangents({ key, modulus, seed0, seedMinus, roots, cover, tangentCoefficients }) {
  const squareModulus = modulus * modulus;
  const [d0, dPlus, dMinus] = cover.coverClasses;
  const { J, P, H, a, b } = cover;
  const anchor = roots[1] + squareModulus * dPlus;
  assert.equal(anchor * J, d0 * (4n * P ** 3n + squareModulus * a));
  assert.equal((anchor - roots[2]) * J, dMinus * (4n * b ** 3n - squareModulus * H));
  const q0 = mod((4n * P ** 3n + squareModulus * a) * inverse(J, squareModulus), squareModulus);
  const qMinus = mod((4n * b ** 3n - squareModulus * H) * inverse(J, squareModulus), squareModulus);
  const point = [liftRootToSquareModulus(seed0, q0, modulus), modulus,
    liftRootToSquareModulus(seedMinus, qMinus, modulus), 1n];
  const values = tangentCoefficients.map(row => mod(evaluate(row, point), squareModulus));
  if (key === "3b+a") {
    assert.equal(values[1] % modulus, 0n);
    values[1] /= modulus;
  }
  assert(values.every(v => gcd(v, modulus) === 1n));
  return values.map(value => mod(value, modulus));
}

function valuation(value, p) {
  assert.notEqual(value, 0n);
  let v = 0;
  while (value % p === 0n) {
    value /= p;
    v++;
  }
  return v;
}

function stripKnown(value, support) {
  let rest = abs(value);
  let extracted = 1n;
  for (let d = gcd(rest, support); d > 1n; d = gcd(rest, support)) {
    extracted *= d;
    rest /= d;
  }
  return extracted;
}

function rowCertificate(rows, row, width) {
  const pivots = new Map();
  for (const [i, { mask }] of rows.entries()) {
    let r = mask;
    let combination = 1n << BigInt(i);
    for (let j = 0; j < width; j++) {
      if (((r >> BigInt(j)) & 1n) === 0n) continue;
      const pivot = pivots.get(j);
      if (!pivot) {
        pivots.set(j, { mask: r, combination });
        break;
      }
      r ^= pivot.mask;
      combination ^= pivot.combination;
    }
  }
  let combination = 0n;
  for (let j = 0; j < width; j++) {
    if (((row >> BigInt(j)) & 1n) === 0n) continue;
    const pivot = pivots.get(j);
    if (!pivot) return { rank: pivots.size, rowIndependent: true };
    row ^= pivot.mask;
    combination ^= pivot.combination;
  }
  return { rank: pivots.size, rowIndependent: false,
    witness: rows.filter((_, i) => ((combination >> BigInt(i)) & 1n) !== 0n) };
}

function signedPrimeFactor(value) {
  if (value === -1n || value === 2n) return value;
  return value % 4n === 1n ? value : -value;
}

const cover = prepareNormCover(29);
const { a, b, P, J, H, T, U, coverClasses, rootTwoAtNegativeNode } = cover;
const roots = [0n, -4n * P ** 3n * H, -4n * J ** 3n * T];
const factorData = JSON.parse(readFileSync(new URL("./factores-base-m29.json", import.meta.url), "utf8"));
const expected = { a, b, "b-a": 2n * P, "b+a": 2n * J, "3b+a": 2n * H, "3b-a": 2n * T };
assert.deepEqual(Object.keys(factorData.residual).sort(), ["3b+a", "a"]);
const modulusA = BigInt(factorData.residual.a);
const modulusH = BigInt(factorData.residual["3b+a"]);
assert.equal(gcd(modulusA, modulusH), 1n);
for (const [key, entries] of Object.entries(factorData.factors)) {
  const remainder = BigInt(factorData.residual[key] ?? 1);
  const known = entries.reduce((n, [p, exponent]) => n * BigInt(p) ** BigInt(exponent), 1n);
  assert.equal(known * remainder, expected[key]);
  assert.equal(gcd(known, remainder), 1n);
}
const primes = [...new Set(Object.values(factorData.factors).flat().map(([p]) => BigInt(p)))];
assert(primes.every(p => gcd(p, modulusA * modulusH) === 1n));
auditPrimeCertificates(primes, new Map(Object.entries(factorData.pocklington).map(([n, list]) =>
  [BigInt(n), list.map(BigInt)])));

const tangentCoefficients = casselsTangentCoefficients({ ...cover, roots });
const rootTwoA = mod(4n * U * inverse(7n * b * b, modulusA), modulusA);
assert.equal(mod(rootTwoA * rootTwoA - 2n, modulusA), 0n);
const rootImagH = mod(U * inverse(2n * b * b, modulusH), modulusH);
assert.equal(mod(rootImagH * rootImagH + 1n, modulusH), 0n);
assert.equal(mod(rootTwoAtNegativeNode * rootTwoAtNegativeNode - 2n, modulusH), 0n);
const rawValuesA = residualTangents({ key: "a", modulus: modulusA, seed0: b, seedMinus: 2n * b * rootTwoA,
  roots, cover, tangentCoefficients });
// L_+ is divided by C_H at every place, including those above C_a.
const valuesA = rawValuesA.map((value, i) => i === 1
  ? mod(value * inverse(modulusH, modulusA), modulusA) : value);
const valuesH = residualTangents({ key: "3b+a", modulus: modulusH,
  seed0: 4n * b * rootImagH * rootTwoAtNegativeNode, seedMinus: 2n * b * rootImagH,
  roots, cover, tangentCoefficients });
const multiplierA = mod(valuesA[1] * valuesA[2], modulusA);
const rawMultiplierA = mod(rawValuesA[1] * rawValuesA[2], modulusA);
const multiplierH = mod(valuesH[0] * valuesH[1], modulusH);
const { bit: knownBit, samples } = fixedCasselsKnownPlaces(primes, { roots, coverClasses, tangentCoefficients,
  tangentDivisors: [1n, modulusH, 1n] });
const oddMultipliers = pair => primes.filter(p => p !== 2n &&
  pair.reduce((sum, i) => sum + valuation(samples.get(p)[i], p), 0) % 2 !== 0);
const atTwo = samples.get(2n);
const signAtA = [1, 2].reduce((sum, i) =>
  sum ^ Number(mod(atTwo[i] >> BigInt(valuation(atTwo[i], 2n)), 4n) === 3n), 0);

export const m29Cassels = {
  knownBit, modulusA, modulusH, rawMultiplierA, multiplierA, multiplierH, signAtA,
  knownCharacterPrimesA: oddMultipliers([1, 2]), knownCharacterPrimesH: oddMultipliers([0, 1]),
};

// Each tuple passed here must belong to Sel_2. Its components can be left unreduced.
export function pairingBit(partner) {
  return partner.reduce((bit, coordinate, i) => bit ^
    jacobiBit(valuesA[i], stripKnown(coordinate, modulusA)) ^
    jacobiBit(valuesH[i], stripKnown(coordinate, modulusH)), knownBit(partner));
}

const [, ePlus, eMinus] = roots;
for (const control of [coverClasses, [2n, 1n, 2n], [ePlus * eMinus, -ePlus, -eMinus],
  [ePlus, ePlus * (ePlus - eMinus), ePlus - eMinus], [eMinus, eMinus - ePlus, eMinus * (eMinus - ePlus)]]) {
  assert.equal(pairingBit(control), 0);
}

function run() {
  const pairs = [[0, 1], [0, 2], [1, 2]];
  const sites = primes.filter(p => p !== 2n).map(p => {
    const collision = pairs.filter(([i, j]) => (roots[i] - roots[j]) % p === 0n);
    assert.equal(collision.length, 1);
    const [[i, j]] = collision;
    const separate = 3 - i - j;
    return { p, pair: [i, j], separate, depth: valuation(roots[i] - roots[j], p),
      nonsplit: jacobiBit(roots[i] - roots[separate], p) === 1 };
  });
  const variables = [{ p: -1n, pair: [0, 1] }, { p: 2n, pair: [0, 2] }, ...sites];
  const tuple = ({ p, pair }) => [0, 1, 2].map(i => pair.includes(i) ? p : 1n);
  const pack = fn => variables.reduce((mask, site, i) => mask | (BigInt(fn(tuple(site), site)) << BigInt(i)), 0n);
  const rows = [];
  for (const site of sites) {
    const { p, pair, separate, depth, nonsplit } = site;
    const activation = pack((_, variable) => Number(variable.p === p));
    const mA = [1, 2].includes(separate) ? p : 1n;
    const mH = [0, 1].includes(separate) ? p : 1n;
    if (nonsplit && depth % 2 === 0) rows.push({ label: "even:" + p, mask: activation, mA: 1n, mH: 1n });
    else rows.push({ label: "node:" + p, mask: pack(t => jacobiBit(t[separate], p)) ^ (nonsplit ? activation : 0n), mA, mH });
    if (pair[0] === 1 && jacobiBit(3n, p) === 1) {
      rows.push({ label: "cuboid:" + p, mask: activation, mA: 1n, mH: 1n });
    }
  }
  rows.push({ label: "2:-1", mask: pack(t => Number(mod(t[1], 4n) !== 1n)), mA: -1n, mH: -1n });
  rows.push({ label: "2:2", mask: pack(t => Number(mod(t[1] * t[1], 16n) !== 1n)), mA: 2n, mH: 2n });
  const casselsMask = pack(knownBit);
  const comparison = rowCertificate(rows, casselsMask, variables.length);
  assert.equal(comparison.rowIndependent, false);
  assert.equal(comparison.witness.reduce((bit, row) => bit ^ row.mask, 0n), casselsMask);
  const adjusted = (values, knownPrimes, block, sign, modulus) => {
    const primesInCassels = knownPrimes.reduce((value, p) => value * signedPrimeFactor(p), sign);
    const primesInCertificate = comparison.witness.reduce((value, row) => value * signedPrimeFactor(row[block]), 1n);
    return mod(values * primesInCassels * primesInCertificate, modulus);
  };
  const combinedA = adjusted(multiplierA, m29Cassels.knownCharacterPrimesA, "mA", signAtA ? -1n : 1n, modulusA);
  const combinedH = adjusted(multiplierH, m29Cassels.knownCharacterPrimesH, "mH", 1n, modulusH);
  const report = { modulusA, modulusH, multiplierA, multiplierH, combinedA, combinedH,
    primes: primes.length, columns: variables.length, rows: rows.length, casselsMask,
    rank: comparison.rank, witness: comparison.witness.map(({ label }) => label),
    fullBlockCharacters: [jacobiBit(combinedA, modulusA), jacobiBit(combinedH, modulusH)] };
  if (process.argv.includes("--detalles")) Object.assign(report, { rows, variables });
  console.log(JSON.stringify(report, (_, value) => typeof value === "bigint" ? String(value) : value));
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) run();
