import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";
import { auditPrimeCertificates } from "./auditar-factores-fibra-m17.mjs";
import { squareRootFloor } from "./cribar-orbita.mjs";

function gcd(n, m) {
  while (m) [n, m] = [m, n % m];
  return n < 0n ? -n : n;
}

function fraction(n, d = 1n) {
  assert.notEqual(d, 0n);
  const g = (d < 0n ? -1n : 1n) * gcd(n, d);
  return [n / g, d / g];
}

const add = ([n, d], [u, v]) => fraction(n * v + u * d, d * v);
const sub = (r, [u, v]) => add(r, [-u, v]);
const mul = ([n, d], [u, v]) => fraction(n * u, d * v);
const div = ([n, d], [u, v]) => fraction(n * v, d * u);
const scale = ([n, d], c) => fraction(n * c, d);
const sq = n => mul(n, n);
const eq = ([n, d], [u, v]) => n === u && d === v;

function addPoints(left, right) {
  if (left === null) return right;
  if (right === null) return left;
  const [x, y] = left;
  const [u, v] = right;
  if (eq(x, u) && eq(y, scale(v, -1n))) return null;
  const slope = eq(x, u)
    ? div(add(add(scale(sq(x), 3n), scale(x, 36n)), fraction(32n)), scale(y, 2n))
    : div(sub(v, y), sub(u, x));
  const result = sub(sub(sub(sq(slope), fraction(18n)), x), u);
  return [result, sub(mul(slope, sub(x, result)), y)];
}

const generator = [fraction(2n), fraction(12n)];
const torsion = [fraction(0n), fraction(0n)];
function pointMultiple(n) {
  let point = null;
  for (let k = 0; k < Math.abs(n); k++) point = addPoints(point, generator);
  return n >= 0 ? point : [point[0], scale(point[1], -1n)];
}

function signedParameter(point) {
  const [X, Y] = point;
  return div(sub(add(Y, scale(X, 10n)), fraction(8n)), add(add(Y, scale(X, 2n)), fraction(8n)));
}

export function parametersForNormIndex(index) {
  assert(Number.isSafeInteger(index) && index >= 3 && index % 2 === 1);
  const n = (index + 1) / 2;
  const point = pointMultiple(n);
  const previous = pointMultiple(n - 1);
  const shifted = addPoints(point, torsion);
  const previousShifted = addPoints(previous, torsion);
  return { point, previous, shifted, previousShifted, v: signedParameter(shifted) };
}

function isogenyData(index) {
  assert(Number.isSafeInteger(index) && index >= 3 && index % 2 === 1);
  const coefficient = (index + 1) / 2;
  const even = coefficient % 2 === 0 ? coefficient : 1 - coefficient;
  const half = pointMultiple(even / 2);
  const twice = addPoints(half, half);
  const lifted = addPoints(twice, torsion);
  const v = signedParameter(lifted);
  assert.deepEqual(v, signedParameter(addPoints(pointMultiple(coefficient), torsion)));
  const u = add(half[0], fraction(2n));
  const image = add(add(u, fraction(12n)), div(fraction(-28n), u));
  const imageSquare = sq(image);
  const dualNumerator = add(sub(imageSquare, scale(image, 24n)), fraction(256n));
  assert.deepEqual(div(dualNumerator, scale(image, 4n)), add(twice[0], fraction(2n)));
  const left = add(sub(imageSquare, scale(image, 32n)), fraction(512n));
  const right = add(sub(imageSquare, scale(image, 16n)), fraction(128n));
  assert.deepEqual(mul(left, right), add(sq(dualNumerator), scale(imageSquare, 64n)));
  return { lifted, v, image, left, right };
}

function certifyM23() {
  const data = JSON.parse(readFileSync(new URL("./factores-completos-fibra-m23.json", import.meta.url), "utf8"));
  const historical = JSON.parse(readFileSync(new URL("./factores-fibra-m23.json", import.meta.url), "utf8"));
  const a = BigInt(data.a);
  const b = BigInt(data.b);
  assert.equal(data.a, historical.a);
  assert.equal(data.b, historical.b);
  assert.deepEqual(data.residual, {});
  const R = BigInt(historical.residual["3b-a"]);
  const { lifted: [X], v, image, left, right } = isogenyData(23);
  assert.deepEqual(v, [a, b]);
  const w = add(mul(div(X, fraction(8n)), sq(sub(v, fraction(1n)))), sub(sq(v), fraction(5n)));
  assert.deepEqual(scale(sq(w), 2n), add(sub(sq(sq(v)), scale(sq(v), 18n)), fraction(49n)));
  const geometric = mul(add(add(sq(X), scale(X, 16n)), fraction(128n)), sq(sq(sub(v, fraction(1n)))));
  const factor = sub(sub(add(add(scale(mul(sq(v), v), 3n), sq(v)), scale(v, 5n)), fraction(41n)), scale(w, 8n));
  assert.deepEqual(geometric, scale(mul(sub(v, fraction(3n)), factor), 32n));

  assert.equal(gcd(R, 2n * 5n * image[1]), 1n);
  const split = [gcd(R, left[0]), gcd(R, right[0])];
  assert(split.every(d => d > 1n && d < R));
  assert.equal(gcd(...split), 1n);
  assert.equal(split[0] * split[1], R);
  assert.deepEqual(data.factors["3b-a"].slice(historical.factors["3b-a"].length),
    split.map(p => [p.toString(), 1]));

  const certificates = new Map(Object.entries(data.pocklington).map(([p, list]) => [
    BigInt(p), list.map(BigInt),
  ]));
  const primes = Object.values(data.factors).flat().map(([p]) => BigInt(p));
  const certified = auditPrimeCertificates(primes, certificates);
  const targets = { a, b, "b-a": b - a, "b+a": b + a, "3b-a": 3n * b - a, "3b+a": 3n * b + a };
  for (const [label, n] of Object.entries(targets)) {
    assert(data.factors[label].every(([, e]) => Number.isSafeInteger(e) && e >= 1));
    assert.equal(data.factors[label].reduce((acc, [p, e]) => acc * BigInt(p) ** BigInt(e), 1n), n);
  }
  return {
    index: 23, split: split.map(String), completeFactorizations: Object.keys(targets).length,
    certifiedPrimesIncludingAuxiliary: certified,
  };
}

export function splitSignedNorm(index) {
  const { v: [num, den], image, left, right } = isogenyData(index);
  if (num === 0n || num <= -den || num >= den) return null;
  let target = 3n * den - num;
  let v2 = 0;
  let v5 = 0;
  while (target % 2n === 0n) {
    target /= 2n;
    v2++;
  }
  while (target % 5n === 0n) {
    target /= 5n;
    v5++;
  }
  assert.equal(gcd(target, image[1]), 1n);
  const parts = [gcd(target, left[0]), gcd(target, right[0])];
  assert.equal(gcd(...parts), 1n);
  assert.equal(parts[0] * parts[1], target);
  return { sign: num > 0n ? 1 : -1, v2, v5, parts };
}

function oddPart(n) {
  assert(n > 0n);
  while (n % 2n === 0n) n /= 2n;
  return n;
}

function oddDenominatorPart(point) {
  const denominator = point[0][1];
  const root = squareRootFloor(denominator);
  assert.equal(root ** 2n, denominator);
  return oddPart(root);
}

export function splitAtUnitValues(index) {
  const { point, previous, shifted, previousShifted, v: [num, den] } = parametersForNormIndex(index);
  assert(-den < num && num < den && num !== 0n);
  const plus = [point, previous].map(oddDenominatorPart);
  const minus = [shifted, previousShifted].map(oddDenominatorPart);
  for (const [[left, right], target] of [[plus, den + num], [minus, den - num]]) {
    assert.equal(left * right, oddPart(target));
    assert.equal(gcd(left, right), 1n);
  }
  return { index, signedNumerator: String(num), denominator: String(den),
    oddPlus: plus.map(String), oddMinus: minus.map(String) };
}

function run() {
  console.log(JSON.stringify(certifyM23()));
  if (process.argv[2] === "--indice") {
    const index = Number(process.argv[3]);
    const result = splitSignedNorm(index);
    assert(result, "No admissible fiber at this index");
    console.log(JSON.stringify({ index, ...result, parts: result.parts.map(String) }));
  } else if (process.argv[2] === "--laterales") {
    console.log(JSON.stringify(splitAtUnitValues(Number(process.argv[3]))));
  } else if (process.argv[2] === "--hasta") {
    const limit = Number(process.argv[3]);
    assert(Number.isSafeInteger(limit) && limit >= 3);
    let admissible = 0;
    let splitPlusCount = 0;
    let splitMinusCount = 0;
    const decomposition = [];
    for (let index = 3; index <= limit; index += 2) {
      const result = splitSignedNorm(index);
      if (result === null) continue;
      admissible++;
      const sides = splitAtUnitValues(index);
      if (sides.oddPlus.every(n => n !== "1")) splitPlusCount++;
      if (sides.oddMinus.every(n => n !== "1")) splitMinusCount++;
      if (result.parts.every(n => n > 1n)) {
        decomposition.push({ index, sign: result.sign, sizes: result.parts.map(n => n.toString().length) });
      }
    }
    console.log(JSON.stringify({ limit, admissible, nontrivialSplits: decomposition, splitPlusCount, splitMinusCount }));
  }
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) run();
