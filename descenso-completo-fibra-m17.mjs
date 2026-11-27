import assert from "node:assert/strict";
import { powerMod, mod } from "./cribar-orbita.mjs";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";
import { auditFactorizations } from "./auditar-factores-fibra-m17.mjs";

export const a = 5767308758417521255373628194554040692882369n;
export const b = 36749846800137237249856632134096290701907969n;
export const roots = [0n, (a - b) ** 3n * (a + 3n * b) / 4n, (a + b) ** 3n * (a - 3n * b) / 4n];

const factorData = [
  ["a", a, 1, 2, 1, false],
  ["b", b, 1, 2, 3, true],
  ["b-a", b - a, 0, 1, 3, true],
  ["b+a", b + a, 0, 2, 3, true],
  ["3b-a", 3n * b - a, 0, 2, 1, false],
  ["3b+a", 3n * b + a, 0, 1, 1, false],
];

const gcd = (x, y) => y === 0n ? (x < 0n ? -x : x) : gcd(y, x % y);

function squareClassBit(x, p) {
  assert.equal(gcd(x, p), 1n);
  const power = powerMod(mod(x, p), (p - 1n) / 2n, p);
  if (power !== 1n && power !== p - 1n) {
    throw new Error(`Euler criterion failed for ${x} modulo ${p}. Check the prime factorization.`);
  }
  return power === 1n ? 0n : 1n;
}

function rowForCharacter(variables, coord, evalCharacter) {
  return variables.reduce((row, variable, j) => {
    if (!variable.pair.includes(coord)) return row;
    return row | (evalCharacter(variable.value) << BigInt(j));
  }, 0n);
}

export function peelRows(rows, columnCount) {
  const pivots = [];
  const nonpivots = [];
  const work = [...rows];
  for (let j = 0; j < columnCount; j++) {
    const bit = 1n << BigInt(j);
    const index = work.findIndex((row, i) => i >= pivots.length && (row & bit) !== 0n);
    if (index < 0) {
      nonpivots.push(j);
      continue;
    }
    const pivot = work[index];
    work[index] = work[pivots.length];
    work[pivots.length] = pivot;
    for (let i = 0; i < work.length; i++) {
      if (i !== pivots.length && (work[i] & bit) !== 0n) work[i] ^= pivot;
    }
    pivots.push(j);
  }
  const basis = nonpivots.map(j => {
    const bit = 1n << BigInt(j);
    return pivots.reduce((vec, k, i) => (work[i] & bit) === 0n ? vec : vec | (1n << BigInt(k)), bit);
  });
  return { basis, rank: pivots.length };
}

export function rowCombinations(rows, target) {
  const pivots = new Map();
  const dependencies = [];
  for (const [i, initial] of rows.entries()) {
    let value = initial;
    let used = 1n << BigInt(i);
    while (value !== 0n) {
      const leading = value.toString(2).length;
      if (!pivots.has(leading)) {
        pivots.set(leading, [value, used]);
        break;
      }
      const [pivot, sources] = pivots.get(leading);
      value ^= pivot;
      used ^= sources;
    }
    if (value === 0n) dependencies.push(used);
  }
  let certificate = 0n;
  while (target !== 0n) {
    const pivot = pivots.get(target.toString(2).length);
    if (pivot === undefined) return [];
    target ^= pivot[0];
    certificate ^= pivot[1];
  }
  assert(dependencies.length <= 16);
  let representations = [certificate];
  for (const relation of dependencies) representations = representations.concat(representations.map(mask => mask ^ relation));
  return representations.map(mask => rows.flatMap((_, i) => (mask & (1n << BigInt(i))) !== 0n ? [i] : []))
    .sort((a, b) => a.length - b.length);
}

export function fullDescentMatrix(factors, { cuboid = false } = {}) {
  assert.equal(gcd(a, b), 1n);
  assert.equal(mod(a - b, 16n), 0n);
  const variables = [
    { value: -1n, pair: [0, 1] },
    { value: 2n, pair: [0, 1] },
  ];
  const bad = new Set();
  const collisions = [];
  for (const [name, value, i, j, scale, alwaysSplit] of factorData) {
    assert(Array.isArray(factors[name]));
    let product = 1n;
    for (const [decimalPrime, exponent] of factors[name]) {
      const p = BigInt(decimalPrime);
      assert(p >= 2n && Number.isSafeInteger(exponent) && exponent >= 1);
      product *= p ** BigInt(exponent);
      if (p === 2n) continue;
      assert(!bad.has(p));
      bad.add(p);
      const m = scale * exponent;
      assert.equal((roots[i] - roots[j]) % p ** BigInt(m), 0n);
      assert.notEqual((roots[i] - roots[j]) % p ** BigInt(m + 1), 0n);
      const separated = 3 - i - j;
      const nonsplit = alwaysSplit ? false : squareClassBit(-3n, p) === 1n;
      assert.equal(nonsplit, squareClassBit(roots[i] - roots[separated], p) === 1n);
      const pair = [i, j];
      collisions.push({ name, p, m, separated, nonsplit, bit: 1n << BigInt(variables.length) });
      variables.push({ value: p, pair });
    }
    assert.equal(product, value, name);
  }
  const rows = [];
  const labels = [];
  for (const { p, m, separated, nonsplit, bit } of collisions) {
    labels.push(p.toString());
    if (nonsplit && m % 2 === 0) {
      rows.push(bit);
    } else {
      const row = rowForCharacter(variables, separated, x => squareClassBit(x, p));
      rows.push(nonsplit ? row ^ bit : row);
    }
  }
  // A square odd unit in Q_2 is congruent to one modulo eight.
  const oneModFour = x => mod(x, 4n) === 1n ? 0n : 1n;
  const squareTwo = x => mod(x * x - 1n, 16n) === 0n ? 0n : 1n;
  rows.push(rowForCharacter(variables, 2, oneModFour));
  rows.push(rowForCharacter(variables, 2, squareTwo));
  labels.push("k- mod 4", "k- symbol 2");
  const descentRows = rows.length;
  if (cuboid) {
    for (const { name, p, bit } of collisions) {
      if ((name === "a" || name === "b") && squareClassBit(3n, p) === 1n) {
        rows.push(bit);
        labels.push(`C at ${p}`);
      }
    }
  }
  const { basis, rank } = peelRows(rows, variables.length);
  const coordinates = vector => variables.reduce((classes, { value, pair }, j) => {
    if ((vector & (1n << BigInt(j))) !== 0n) for (const i of pair) classes[i] *= value;
    return classes;
  }, [1n, 1n, 1n]);
  return { basis, rank, variables, collisions, rows, labels, coordinates, descentRows };
}

const invokedDirectly = process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url;
if (invokedDirectly) {
  const factorizationAudit = auditFactorizations();
  const factors = JSON.parse(readFileSync(new URL("./factores-fibra-m17.json", import.meta.url), "utf8"));
  const cuboid = process.argv.includes("--cuboid");
  const { basis, rank, rows, labels, variables, coordinates } = fullDescentMatrix(factors, { cuboid });
  const signRepresentations = rowCombinations(rows, 1n);
  assert.equal(basis.length, cuboid ? 6 : 7);
  assert.equal(signRepresentations.length > 0, cuboid);
  console.log(JSON.stringify({
    factorizationAudit,
    cuboid,
    dimensions: { rows: rows.length, variables: variables.length, rank, nullity: basis.length },
    rankUpperBound: cuboid ? null : basis.length - 2,
    variables,
    signCert: signRepresentations[0]?.map(i => labels[i]) ?? null,
    maskBasis: basis,
    squareclassBasis: basis.map(coordinates),
  }, (_, x) => typeof x === "bigint" ? String(x) : x, 2));
}
