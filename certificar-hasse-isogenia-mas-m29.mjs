import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { prepareNormCover } from "./auditar-conicas-uniformes-norma.mjs";
import { jacobiBit } from "./calcular-cassels-fibra-m23.mjs";
import { m29Cassels, pairingBit } from "./certificar-cassels-residual-m29.mjs";
import { peelRows } from "./descenso-completo-fibra-m17.mjs";
import { mod, squareRootFloor } from "./cribar-orbita.mjs";

const program = name => fileURLToPath(new URL(name, import.meta.url));
const audit = (name, args = []) => JSON.parse(execFileSync(process.execPath, [program(name), ...args], { encoding: "utf8" }));
const geometry = audit("./certificar-cassels-residual-m29.mjs", ["--detalles"]);
const gamma = audit("./certificar-cuarto-descenso-delta-m29.mjs").gamma.map(BigInt);
const { a, b, P, J, H, T, U } = prepareNormCover(29);
const { modulusA, modulusH } = m29Cassels;
const D = 78651926941670298173298430765783n;
const section = [2n, 1n, 2n];
const shiftedDelta = [P * J, b * P, b * J];
const gammaPlus = gamma[1];
const dClass = [D, 1n, D];
const times = (a, b) => a.map((value, i) => value * b[i]);
const square = value => value > 0n && squareRootFloor(value) ** 2n === value;
const sameClass = (a, b) => square(a * b);
const covers = [section, shiftedDelta, gamma, dClass].reduce((values, entry) =>
  values.concat(values.map(old => times(old, entry))), [[1n, 1n, 1n]]);

const sites = geometry.variables.map(entry => ({ ...entry, p: BigInt(entry.p) }));
const knownRows = geometry.rows.filter(row => !row.label.startsWith("cuboid:")).map(row => BigInt(row.mask));
const { rank: rankKnown, basis: kernelKnown } = peelRows(knownRows, sites.length);
assert.equal(rankKnown, 54);
assert.equal(kernelKnown.length, 4);
const ternaryFromMask = mask => sites.reduce((tuple, { p, pair }, i) => tuple.map((d, j) =>
  (mask >> BigInt(i) & 1n) && pair.includes(j) ? d * p : d), [1n, 1n, 1n]);
const allComputed = kernelKnown.reduce((list, entry) => list.concat(list.map(old => old ^ entry)), [0n]).map(ternaryFromMask);
assert(covers.every(tuple => allComputed.filter(value => times(tuple, value).every(square)).length === 1));

const ePlus = -4n * P ** 3n * H;
const eMinus = -4n * J ** 3n * T;
assert(eMinus < ePlus && ePlus < 0n);
assert.equal(mod(-ePlus / 4n, 8n), 1n);
assert.equal(mod(eMinus, 8192n), 4096n);
for (const tuple of [gamma, shiftedDelta]) {
  assert(tuple.every(value => value > 0n));
  const x = 64n * tuple[0];
  assert.equal(mod((x - ePlus) / 4n, 8n), 1n);
  assert.equal(mod(tuple[1], 8n), 1n);
  let depth = 0n;
  let oddPart = x;
  while (oddPart % 2n === 0n) {
    oddPart /= 2n;
    depth++;
  }
  assert.equal(mod(eMinus, 1n << (depth + 3n)), 0n);
  assert(square(tuple.reduce((d, value) => d * value, 1n)));
}

// At C_a the + root collides with -, and at C_H it collides with 0.
// At either kind of node an unramified pair with separated coordinate one is soluble.
assert.equal(mod(ePlus - eMinus, modulusA), 0n);
assert.equal(mod(ePlus, modulusH), 0n);
const gcd = (x, y) => y === 0n ? (x < 0n ? -x : x) : gcd(y, x % y);
assert.equal(gcd(ePlus, modulusA), 1n);
assert.equal(gcd(eMinus, modulusH), 1n);
assert.equal(gcd(gammaPlus, modulusA * modulusH), 1n);
assert.equal(mod(U ** 2n + 4n * b ** 4n, modulusH), 0n);

const plusColumns = [-1n, ...sites.slice(2).filter(({ pair }) => pair.includes(1)).map(({ p }) => p)];
function scalarSystem(columns) {
  const pack = fn => columns.reduce((mask, p, j) => mask | (BigInt(fn(p)) << BigInt(j)), 0n);
  const rows = sites.slice(2).flatMap(({ p, separate, nonsplit, depth }) => {
    if (separate === 1 && !nonsplit) return [pack(value => jacobiBit(value, p))];
    if (separate !== 1 && nonsplit && depth % 2 === 0) return [pack(value => Number(value === p))];
    return [];
  });
  rows.push(pack(value => Number(mod(value, 4n) !== 1n)), pack(value => Number(![1n, 7n].includes(mod(value, 8n)))));
  return rows;
}
const scalarRows = scalarSystem(plusColumns);
const { rank, basis } = peelRows(scalarRows, plusColumns.length);
const scalars = basis.map(mask => plusColumns.reduce((d, p, i) => (mask >> BigInt(i) & 1n) ? d * p : d, 1n));
assert.equal(rank, 25);
assert.deepEqual(scalars.map((value, i) => sameClass(value, [b * P, gammaPlus][i])), [true, true]);
const fullColumns = [...plusColumns, modulusA, modulusH];
const { basis: fullBasis } = peelRows(scalarSystem(fullColumns), fullColumns.length);
assert.equal(fullBasis.length, 4);
assert(!square(modulusA) && !square(modulusH));
assert.equal(gcd(P * H, modulusA), 1n);
assert.equal(gcd(a * b, modulusH), 1n);
assert.equal(H % modulusH, 0n);
assert.equal(a % modulusA, 0n);

const lifts = allComputed.filter(([, kPlus]) => sameClass(kPlus, gammaPlus));
assert.equal(lifts.length, 4);
assert(lifts.every(tuple => pairingBit(tuple) === 1));
const liftsProduct = allComputed.filter(([, kPlus]) => sameClass(kPlus, b * P * gammaPlus));
assert.equal(liftsProduct.length, 4);
assert(liftsProduct.every(tuple => pairingBit(tuple) === 1));

const polynomialA = 2n * ePlus - eMinus;
const polynomialB = ePlus * (ePlus - eMinus);
assert.equal(polynomialA ** 2n - 4n * polynomialB, eMinus ** 2n);
assert.equal(polynomialB % gammaPlus, 0n);
assert(polynomialB / gammaPlus < 0n);
assert(!square(gammaPlus));
const quartic = [gammaPlus, polynomialA, polynomialB / gammaPlus];
assert.deepEqual(quartic.map(coefficient => gammaPlus ** 2n * coefficient),
  [gammaPlus ** 3n, polynomialA * gammaPlus ** 2n, polynomialB * gammaPlus]);

console.log(JSON.stringify({ knownPrimesIncludingTwo: sites.length - 1,
  scalarColumns: plusColumns.length, scalarRows: scalarRows.length, scalarRank: rank,
  unramifiedIsogenySelmerDimension: scalars.length, completeIsogenySelmerDimension: fullBasis.length, scalarWitness: gammaPlus,
  possibleRationalLiftClasses: lifts.length, casselsBits: lifts.map(pairingBit),
  quarticRationalBoundaryPoints: 0, shaKernelDimensionLowerBound: 1,
  ...(["--details", "--detalles"].some(flag => process.argv.includes(flag)) ? { quartic, scalarBasis: scalars } : {}),
}, (_, value) => typeof value === "bigint" ? String(value) : value));
