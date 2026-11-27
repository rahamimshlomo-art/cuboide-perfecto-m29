import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { prepareNormCover } from "./auditar-conicas-uniformes-norma.mjs";
import { jacobiBit } from "./calcular-cassels-fibra-m23.mjs";
import { m29Cassels, pairingBit } from "./certificar-cassels-residual-m29.mjs";
import { mod, squareRootFloor } from "./cribar-orbita.mjs";

const { modulusA, modulusH } = m29Cassels;
const D = 78651926941670298173298430765783n;
const common = 2905182703n * 699277529441n;
const plusSupport = 7n * 31n * 1201n * 3137n * 56599n * 17364708474209n * 39477121861021818049n * 593n;
const minusSupport = 3n * 103n * 113n * 223n * 479n * 82529n * 143977n * 163409n * 16061233n *
  29n * 43866337n * 27283456806489612844563864245524182584520233595085961n;
const gamma = [plusSupport * minusSupport, common * plusSupport, common * minusSupport];
const dClass = [D, 1n, D];
const multiply = (left, right) => left.map((value, i) => value * right[i]);
const gammaD = multiply(gamma, dClass);
const gcd = (x, y) => y === 0n ? x : gcd(y, x % y);
const blocks = [modulusA, modulusH];

const auditor = fileURLToPath(new URL("./buscar-selmer-en-bloques-m29.mjs", import.meta.url));
const report = JSON.parse(execFileSync(process.execPath, [auditor, "--detalles"], { encoding: "utf8" }));
const permitted = [...report.certified, ...report.unverified].map(({ classes }) => classes.map(BigInt));
const empty = permitted.filter(entry => entry.every(value => gcd(value, modulusA * modulusH) === 1n));
assert.equal(empty.length, 16);
const { b, P, J, H, T } = prepareNormCover(29);
const section = [2n, 1n, 2n];
const deltaWithTorsion = [P * J, b * P, b * J];
const sameClasses = (left, right) => multiply(left, right).every(value =>
  value > 0n && squareRootFloor(value) ** 2n === value);
const generated = [section, deltaWithTorsion, gamma, dClass].reduce((list, entry) =>
  list.concat(list.map(old => multiply(old, entry))), [[1n, 1n, 1n]]);
assert(empty.every(entry => generated.filter(other => sameClasses(entry, other)).length === 1));

// For the two proven local classes the separated coordinates are squares at
// every unresolved prime. The modular roots of 2 and -1 are certified by the Cassels auditor.
assert.equal(mod((b * b - 4n * deltaWithTorsion[0]), modulusA), 0n);
assert.equal(mod(b * b + deltaWithTorsion[2], modulusH), 0n);
assert.equal(pairingBit(section), 0);
assert.equal(pairingBit(deltaWithTorsion), 0);

// Explicit local Kummer representatives at 2 for the two extra generators.
const minusEPlus = 4n * P ** 3n * H;
const minusEMinus = 4n * J ** 3n * T;
assert.equal(mod(minusEPlus / 4n, 8n), 1n);
assert.equal(mod(minusEMinus, 512n), 0n);
for (const entry of [gamma, dClass]) {
  assert(entry.every(value => value > 0n && value % 2n === 1n));
  assert.equal(mod(entry[1], 8n), 1n);
  const x = 64n * entry[0];
  assert.equal(mod((x + minusEPlus) / 4n, 8n), 1n);
  assert.equal(mod((x + minusEMinus) / 64n, 8n), mod(entry[2], 8n));
}

for (const entry of [gamma, gammaD, dClass]) {
  assert(entry.every(value => gcd(value, modulusA * modulusH) === 1n));
  assert.equal(jacobiBit(entry[0], modulusA), 0);
  assert.equal(jacobiBit(entry[2], modulusH), 0);
}

const knownPlaceBits = [pairingBit(gamma), pairingBit(gammaD), pairingBit(dClass)];
assert.deepEqual(knownPlaceBits, [1, 1, 0]);

function splitFromConstant(modulus, numerator, denominator) {
  for (let value of [numerator, denominator]) {
    assert.notEqual(value, 0n);
    if (value < 0n) value = -value;
    let common = gcd(modulus, value);
    while (common === modulus) {
      value /= modulus;
      common = gcd(modulus, value);
    }
    if (common !== 1n) return common;
  }
  return null;
}

function negativeDivisorFromConstant(modulus, character, numerator, denominator) {
  assert.equal(jacobiBit(character, modulus), 0);
  let value = numerator * denominator;
  if (value < 0n) value = -value;
  assert(value > 0n);
  for (let part = gcd(modulus, value); part !== 1n; part = gcd(modulus, value)) {
    if (jacobiBit(character, part)) {
      assert(part < modulus);
      return part;
    }
    value /= part;
  }
  return null;
}

assert.equal(splitFromConstant(45n, 45n * 5n, 1n), 5n);
assert.equal(splitFromConstant(45n, 1n, 45n * 45n), null);
assert.equal(negativeDivisorFromConstant(3773n, 6n, 3773n * 7n, 1n), 7n);
assert.equal(negativeDivisorFromConstant(3773n, 6n, 1n, 7n), 7n);
assert.equal(negativeDivisorFromConstant(3773n, 6n, 1n, 3773n * 3773n), null);
const args = process.argv.slice(2);
const constantOption = args[0] === "--constante";
assert(args.length === 0 || args.length === 2 || constantOption && args.length === 3);
if (constantOption) {
  const [numerator, denominator] = args.slice(1).map(BigInt);
  assert.equal(gcd(numerator < 0n ? -numerator : numerator, denominator < 0n ? -denominator : denominator), 1n);
  const properFactors = blocks.map(modulus => splitFromConstant(modulus, numerator, denominator));
  const negativeCharacterFactors = [gamma, gammaD].map(entry => blocks.map((modulus, i) =>
    negativeDivisorFromConstant(modulus, entry[2 * i], numerator, denominator)));
  console.log(JSON.stringify({ suppliedConstant: [numerator, denominator], properFactors, negativeCharacterFactors },
    (_, value) => typeof value === "bigint" ? String(value) : value));
  process.exit(0);
}
const supplied = args.map(BigInt);
const test = supplied.length === 2 ? supplied : [1n, 1n];
assert(test.every((value, i) => value > 0n && blocks[i] % value === 0n));
const values = [gamma, gammaD, dClass].map(entry => jacobiBit(entry[0], test[0]) ^ jacobiBit(entry[2], test[1]));
assert.equal(values[0] ^ values[1], values[2]);
for (const a of [1n, modulusA]) for (const h of [1n, modulusH]) {
  assert.equal(jacobiBit(gamma[0], a) ^ jacobiBit(gamma[2], h), 0);
}

console.log(JSON.stringify({ gamma, gammaD, knownPlaceBits, unramifiedProbeSpace: empty.length,
  testedSupports: test, products: values.map(bit => bit ? -1 : 1),
  requiredProducts: [-1, -1, 1], compatible: values.every((bit, i) => bit === knownPlaceBits[i]),
}, (_, value) => typeof value === "bigint" ? String(value) : value));
