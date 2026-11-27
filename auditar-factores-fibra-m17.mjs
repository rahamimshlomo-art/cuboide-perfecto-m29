import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pathToFileURL } from "node:url";

const a = 5767308758417521255373628194554040692882369n;
const b = 36749846800137237249856632134096290701907969n;

// Each row supplies prime divisors of p−1 for Pocklington, with witness 2.
const divisors = new Map([
  [2855718223n, [67993291n]],
  [1334365796017n, [821n, 59n, 31n]],
  [3641376315443n, [80107n, 12413n]],
  [810190984027n, [31645613n]],
  [15948836666756757177074963167n, [3641376315443n, 810190984027n]],
  [175718583039971n, [15856459n]],
  [2383798297520246587n, [175718583039971n]],
  [140853927146551n, [1467749n, 1303n]],
  [36749846800137237249856632134096290701907969n, [2383798297520246587n, 140853927146551n]],
  [76292956097n, [24328111n]],
  [535755897121n, [38488211n]],
  [701791336866011393n, [2855718223n]],
  [438745709242324699n, [72400247n, 268403n]],
  [4864812424078896262513n, [438745709242324699n]],
  [35418636827813n, [2758307n, 157n]],
  [5962041238455142845313n, [35418636827813n]],
]);

function gcd(a, b) {
  while (b) [a, b] = [b, a % b];
  return a < 0n ? -a : a;
}

function powerOfTwo(exponent, modulus) {
  let base = 2n;
  let power = 1n;
  for (let e = exponent; e > 0n; e >>= 1n) {
    if (e & 1n) power = power * base % modulus;
    base = base * base % modulus;
  }
  return power;
}

function verifyPrime(p, verified, certificates = divisors) {
  if (verified.has(p)) return;
  assert(p >= 2n);
  if (p < 1000000000n) {
    assert(p === 2n || p % 2n === 1n);
    for (let d = 3n; d * d <= p; d += 2n) assert.notEqual(p % d, 0n);
  } else {
    const factors = certificates.get(p);
    assert(factors, `No certificate for ${p}`);
    assert.equal(new Set(factors).size, factors.length);
    const product = factors.reduce((n, q) => n * q, 1n);
    assert.equal((p - 1n) % product, 0n);
    assert(product ** 2n > p);
    assert.equal(powerOfTwo(p - 1n, p), 1n);
    for (const q of factors) {
      assert(q < p);
      verifyPrime(q, verified, certificates);
      assert.equal(gcd(powerOfTwo((p - 1n) / q, p) - 1n, p), 1n);
    }
  }
  verified.add(p);
}

export function auditPrimeCertificates(primes, certificates) {
  const verified = new Set();
  for (const p of primes) verifyPrime(p, verified, certificates);
  return verified.size;
}

export function auditFactorizations() {
  const file = new URL("./factores-fibra-m17.json", import.meta.url);
  const entries = JSON.parse(readFileSync(file, "utf8"));
  const values = { a, b, "b-a": b - a, "b+a": b + a, "3b-a": 3n * b - a, "3b+a": 3n * b + a };
  assert.deepEqual(Object.keys(entries), Object.keys(values));
  const verified = new Set();
  for (const [key, value] of Object.entries(values)) {
    let product = 1n;
    const distinct = new Set();
    for (const [factor, exponent] of entries[key]) {
      const p = BigInt(factor);
      assert(Number.isSafeInteger(exponent) && exponent > 0);
      assert(!distinct.has(p));
      distinct.add(p);
      verifyPrime(p, verified);
      product *= p ** BigInt(exponent);
    }
    assert.equal(product, value);
  }
  return { factorizationCount: Object.keys(values).length, verifiedPrimeCount: verified.size };
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  console.log(JSON.stringify(auditFactorizations()));
}
