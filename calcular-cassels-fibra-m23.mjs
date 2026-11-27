import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";
import { mod, powerMod, squareRootFloor } from "./cribar-orbita.mjs";
import { a, b, H, T, P, J, U, conicPoints, equations } from "./preparar-cassels-fibra-m23.mjs";
import { auditPrimeCertificates } from "./auditar-factores-fibra-m17.mjs";

const roots = [0n, -4n * P ** 3n * H, -4n * J ** 3n * T];
const offsets = [[1, 2], [0, 2], [0, 1]];
const abs = n => n < 0n ? -n : n;
const gcd = (a, b) => b === 0n ? abs(a) : gcd(b, a % b);

const source = JSON.parse(readFileSync(new URL("./factores-fibra-m23.json", import.meta.url), "utf8"));
assert.equal(BigInt(source.a), a);
assert.equal(BigInt(source.b), b);
const targets = { a, b, "b-a": 2n * P, "b+a": 2n * J, "3b-a": 2n * T, "3b+a": 2n * H };
const residual = Object.fromEntries(Object.entries(source.residual).map(([key, value]) => [key, BigInt(value)]));
for (const [key, entries] of Object.entries(source.factors)) {
  const product = entries.reduce((n, [p, e]) => n * BigInt(p) ** BigInt(e), residual[key] ?? 1n);
  assert.equal(product, targets[key]);
}
const primes = [...new Set(Object.values(source.factors).flatMap(factors => factors.map(([p]) => BigInt(p))))];
const proof = new Map(Object.entries(source.pocklington).map(([p, entries]) => [BigInt(p), entries.map(BigInt)]));
auditPrimeCertificates(primes, proof);
assert.equal(residual["3b+a"] ?? 1n, 1n);
const minusResidual = residual["3b-a"] ?? 1n;
assert(primes.every(p => minusResidual % p !== 0n));

export function inverse(a, n) {
  let [r, s] = [n, mod(a, n)];
  let [x, y] = [0n, 1n];
  while (s !== 0n) {
    const q = r / s;
    [r, s] = [s, r - q * s];
    [x, y] = [y, x - q * y];
  }
  assert.equal(r, 1n);
  return mod(x, n);
}

export function jacobiBit(a, n) {
  let x = mod(a, n);
  let sign = 0n;
  while (x !== 0n) {
    while (x % 2n === 0n) {
      x /= 2n;
      if (n % 8n === 3n || n % 8n === 5n) sign ^= 1n;
    }
    if (x % 4n === 3n && n % 4n === 3n) sign ^= 1n;
    [x, n] = [n % x, x];
  }
  assert.equal(n, 1n);
  return Number(sign);
}

function parts(value, p) {
  assert.notEqual(value, 0n);
  let v = 0;
  while (value % p === 0n) {
    value /= p;
    v++;
  }
  return { v, u: value };
}

function oddHilbert(x, y, p) {
  const { v: a, u } = parts(x, p);
  const { v: b, u: v } = parts(y, p);
  return ((a * b * Number(p % 4n === 3n)) ^ (b * jacobiBit(u, p)) ^ (a * jacobiBit(v, p))) & 1;
}

function twoHilbert(x, y) {
  const { v: a, u } = parts(x, 2n);
  const { v: b, u: v } = parts(y, 2n);
  const U = mod(u, 8n);
  const V = mod(v, 8n);
  return Number(((U - 1n) * (V - 1n) / 4n + BigInt(a) * (V * V - 1n) / 8n +
    BigInt(b) * (U * U - 1n) / 8n) & 1n);
}

export function oddSquareRoot(value, p) {
  const u = mod(value, p);
  assert(u !== 0n && jacobiBit(u, p) === 0);
  if (p % 4n === 3n) return powerMod(u, (p + 1n) / 4n, p);
  let q = p - 1n;
  let s = 0;
  while (q % 2n === 0n) {
    q /= 2n;
    s++;
  }
  let z = 2n;
  while (jacobiBit(z, p) === 0) z++;
  let c = powerMod(z, q, p);
  let root = powerMod(u, (q + 1n) / 2n, p);
  let t = powerMod(u, q, p);
  while (t !== 1n) {
    let f = t;
    let i = 0;
    while (f !== 1n && i < s) {
      f = f * f % p;
      i++;
    }
    assert(i < s);
    const g = powerMod(c, 1n << BigInt(s - i - 1), p);
    root = root * g % p;
    c = g * g % p;
    t = t * c % p;
    s = i;
  }
  return root;
}

function liftSquareRoot(unit, p, precision) {
  const modulus = p ** BigInt(precision);
  const u = mod(unit, modulus);
  let root;
  if (p === 2n) {
    assert.equal(u % 8n, 1n);
    root = 1n;
    for (let step = 3; step < precision; step++) {
      const threshold = 1n << BigInt(step);
      if ((root * root - u) % (2n * threshold) !== 0n) root += threshold / 2n;
    }
  } else {
    root = oddSquareRoot(u, p);
    const correction = inverse(2n * root, p);
    for (let threshold = p; threshold < modulus; threshold *= p) {
      const difference = (u - root * root) / threshold;
      root += threshold * mod(difference * correction, p);
    }
  }
  assert.equal(mod(root * root - u, modulus), 0n);
  return root;
}

function squareRootClass(n, d, p) {
  if (n === 0n) return null;
  const { v: vn, u: un } = parts(n, p);
  const { v: vd, u: ud } = parts(d, p);
  if ((vn - vd) % 2 !== 0) return null;
  if (p === 2n ? mod(un * ud, 8n) !== 1n : jacobiBit(un * ud, p) !== 0) return null;
  return [(vn - vd) / 2, un, ud];
}

function* localAbscissas(p, context) {
  const { roots: fiberRoots = roots, specialAbscissa } = context;
  if (specialAbscissa) yield specialAbscissa;
  const maxDepth = Math.max(...fiberRoots.flatMap((root, i) =>
    fiberRoots.slice(i + 1).map(other => parts(root - other, p).v)));
  let power = 1n;
  for (let depth = 0; depth <= maxDepth + 3; depth++) {
    for (let u = 1n; u <= 32n; u++) {
      if (u % p === 0n) continue;
      for (const root of fiberRoots) {
        yield [root + u * power, 1n];
        yield [root - u * power, 1n];
      }
    }
    power *= p;
  }
  yield [1n, p * p];
}

function linearEvaluation(row, point) {
  return row.reduce((value, coefficient, i) => value + coefficient * point[i], 0n);
}

function* localEvaluations(p, precision, context) {
  const { tangentCoefficients, coverClasses, roots: fiberRoots = roots } = context;
  const modulus = p ** BigInt(precision);
  for (const [n, d] of localAbscissas(p, context)) {
    const coordinates = fiberRoots.map((e, i) => squareRootClass(n - d * e, d * coverClasses[i], p));
    if (coordinates.includes(null)) continue;
    const scale = Math.max(0, ...coordinates.map(([k]) => -k));
    const t = p ** BigInt(scale);
    const z = coordinates.map(([k, u, v]) =>
      p ** BigInt(scale + k) * liftSquareRoot(mod(u * inverse(v, modulus), modulus), p, precision));
    for (let mask = 0; mask < 8; mask++) {
      const point = z.map((x, i) => (mask >> i) & 1 ? -x : x).concat(t);
      yield tangentCoefficients.map(row => mod(linearEvaluation(row, point), modulus));
    }
  }
}

const determined = (v, p, precision) => v !== 0n && (p !== 2n || parts(v, p).v <= precision - 3);

function localSamples(p, precision, partner, context) {
  const relevant = partner.map(c => squareRootClass(c, 1n, p) === null);
  if (relevant.every(flag => !flag)) return { bit: 0, samples: 0 };
  let bit;
  let samples = 0;
  for (const residues of localEvaluations(p, precision, context)) {
      if (residues.some((v, i) => relevant[i] && !determined(v, p, precision))) continue;
      const value = residues.reduce((sum, r, i) => {
        if (!relevant[i]) return sum;
        return sum ^ (p === 2n ? twoHilbert(r, partner[i]) : oddHilbert(r, partner[i], p));
      }, 0);
      if (bit === undefined) bit = value;
      else assert.equal(value, bit, `local class inconsistency at ${p}`);
      samples++;
      if (samples >= 3) return { bit, samples };
  }
  assert(samples > 0, `No usable local point at ${p}`);
  return { bit, samples };
}

function* realSigns({ coverClasses, tangentCoefficients, roots: fiberRoots = roots, realScale = b ** 4n }) {
  const scale = 1n << 512n;
  for (const k of [1n, 2n, 3n]) {
    const n = coverClasses[0] < 0n ? fiberRoots[1] * k + fiberRoots[2] * (4n - k) : k * realScale;
    const z = fiberRoots.map((root, i) => {
      const numerator = (n - 4n * root) * scale * scale;
      const denominator = 4n * coverClasses[i];
      assert(numerator / denominator >= 0n);
      return squareRootFloor(numerator / denominator);
    }).concat(scale);
    yield tangentCoefficients.map(row => {
      const value = linearEvaluation(row, z);
      if (abs(value) <= row.slice(0, 3).reduce((s, c) => s + abs(c), 0n)) return null;
      return Number(value < 0n);
    });
  }
}

function realPairing(partner, context) {
  if (partner.every(value => value > 0n)) return 0;
  let bit;
  for (const signs of realSigns(context)) {
    if (signs.some((s, i) => s === null && partner[i] < 0n)) continue;
    const value = signs.reduce((sum, s, i) => sum ^ Number(s === 1 && partner[i] < 0n), 0);
    if (bit === undefined) bit = value;
    else assert.equal(value, bit, "real class inconsistency");
  }
  assert.notEqual(bit, undefined);
  return bit;
}

function removeSupport(value, from) {
  let rest = abs(value);
  let support = 1n;
  let common;
  while ((common = gcd(rest, from)) !== 1n) {
    rest /= common;
    support *= common;
  }
  return support;
}

function residualWitness(R, context, point, anchor) {
  if (R === 1n) return [1n, 1n, 1n];
  const { tangentCoefficients, coverClasses } = context;
  for (const [i, v] of point.slice(0, 3).entries()) {
    assert.equal(mod(coverClasses[i] * v * v - (anchor - roots[i] * point[3] ** 2n), R), 0n);
    if (gcd(2n * coverClasses[i] * v, R) !== 1n) return null;
  }
  const values = tangentCoefficients.map(row => mod(linearEvaluation(row, point), R));
  if (values.some(v => gcd(v, R) !== 1n)) return null;
  return values;
}

export function casselsTangentCoefficients({ coverClasses, points, equations, roots: fiberRoots = roots }) {
  return points.map(([x, y, t], i) => {
    const [A, B, C] = equations[i];
    const [j, k] = offsets[i];
    assert.equal(A * coverClasses[k], -B * coverClasses[j]);
    assert.equal(A * (fiberRoots[k] - fiberRoots[j]), C * coverClasses[j]);
    assert.equal(A * x * x + B * y * y, C * t * t);
    const values = [0n, 0n, 0n, -C * t];
    values[offsets[i][0]] = A * x;
    values[offsets[i][1]] = B * y;
    const content = values.reduce(gcd, 0n);
    return values.map(value => value / content);
  });
}

export function buildPairingContext({ coverClasses, points, equations, specialAbscissa, residualPoint }) {
  const tangentCoefficients = casselsTangentCoefficients({ coverClasses, points, equations });
  const context = { tangentCoefficients, coverClasses, specialAbscissa };
  const candidate = residualPoint(minusResidual);
  for (const { point, anchor } of Array.isArray(candidate) ? candidate : [candidate]) {
    const tangents = residualWitness(minusResidual, context, point, anchor);
    if (tangents !== null) return { ...context, residualTangents: tangents };
  }
  throw new Error("No auxiliary point in the residue field has all three tangents as units");
}

const deltaContext = buildPairingContext({
  coverClasses: [-H * J, -a * H, a * J],
  points: conicPoints,
  equations,
  specialAbscissa: [-H * J * (2n * P) ** 2n, 1n],
  residualPoint: R => {
    const squareRootMinusOne = mod(U * inverse(2n * b * b, R), R);
    assert.equal(mod(squareRootMinusOne ** 2n + 1n, R), 0n);
    return { anchor: -24n * b ** 4n, point: [2n * b, 2n * b, 2n * b * squareRootMinusOne, 1n] };
  },
});

// The partner must already have been certified in Sel_2.
export function knownPrimePairing(partner, context = deltaContext) {
  const locals = new Map();
  const partnerProduct = partner.reduce((product, d) => product * d, 1n);
  assert(partnerProduct > 0n && squareRootFloor(partnerProduct) ** 2n === partnerProduct);
  for (const p of primes) locals.set(p.toString(), localSamples(p, 36, partner, context));
  locals.set("infinity", { bit: realPairing(partner, context) });
  const atKnownPlaces = [...locals.values()].reduce((sum, { bit }) => sum ^ bit, 0);
  const atResidual = context.residualTangents.reduce((bit, value, i) =>
    bit ^ jacobiBit(value, removeSupport(partner[i], minusResidual)), 0);
  return { atKnownPlaces, atResidual, pairingBit: atKnownPlaces ^ atResidual, locals: Object.fromEntries(locals) };
}

export function fixedCasselsLinearFunctional(context = deltaContext) {
  const { samples, bit: knownBit } = fixedCasselsKnownPlaces(primes, context);
  const multiplier = [...samples].reduce((n, [p, values]) =>
    (parts(values[0], p).v + parts(values[2], p).v) % 2 === 0 ? n : n * p,
  context.residualTangents[0] * context.residualTangents[2]);
  const bit = partner => {
    return context.residualTangents.reduce((v, L, i) =>
      v ^ jacobiBit(L, removeSupport(partner[i], minusResidual)), knownBit(partner));
  };
  return { bit, multiplier, minusResidual };
}

export function fixedCasselsKnownPlaces(places, context) {
  const precision = 36;
  const divisors = context.tangentDivisors ?? [1n, 1n, 1n];
  assert(divisors.every(n => n > 0n));
  const samples = new Map(places.map(p => {
    const modulus = p ** BigInt(precision);
    const inverses = divisors.map(d => inverse(d, modulus));
    for (const values of localEvaluations(p, precision, context)) {
      if (values.every(v => determined(v, p, precision))) {
        return [p, values.map((value, i) => mod(value * inverses[i], modulus))];
      }
    }
    throw new Error(`No fixed local point at ${p}`);
  }));
  const signs = [...realSigns(context)].find(values => !values.includes(null));
  assert(signs);
  const bit = partner => {
    const real = signs.reduce((v, sign, i) => v ^ Number(sign === 1 && partner[i] < 0n), 0);
    return [...samples].reduce((v, [p, values]) => values.reduce(
      (w, L, i) => w ^ (p === 2n ? twoHilbert(L, partner[i]) : oddHilbert(L, partner[i], p)), v), real);
  };
  return { samples, bit };
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  const partner = process.argv.slice(2).map(BigInt);
  const isControl = partner.length === 0;
  if (isControl) partner.push(2n, 1n, 2n);
  assert.equal(partner.length, 3);
  const result = knownPrimePairing(partner);
  if (isControl) assert.equal(result.atKnownPlaces ^ result.atResidual, 0);
  console.log(JSON.stringify({ isControl, ...result }));
}
