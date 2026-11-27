import assert from "node:assert/strict";
import { pathToFileURL } from "node:url";
import { parametersForNormIndex } from "./certificar-factor-isogenia-m23.mjs";
import { conjugate, gaussianNormWitness, inverse, multiply, norms } from "./preparar-cassels-fibra-m23.mjs";
import { mod, squareRootFloor } from "./cribar-orbita.mjs";

const abs = n => n < 0n ? -n : n;
const gcd = (x, y) => y === 0n ? abs(x) : gcd(y, x % y);

function halfOfShiftedX([x, d]) {
  const n = x + 2n * d;
  const m = 2n * d;
  const divisor = gcd(n, m);
  const numerator = n / divisor;
  const denominator = m / divisor;
  assert(numerator > 0n && denominator > 0n);
  const sn = squareRootFloor(numerator);
  const sd = squareRootFloor(denominator);
  assert.equal(sn * sn, numerator);
  assert.equal(sd * sd, denominator);
  return [sn, sd];
}

function denominatorRoot([[xn, xd], [yn, yd]], b) {
  assert.equal(gcd(xd * yd, b), 1n);
  assert.equal(mod(xn * xn + 16n * xn * xd + 32n * xd * xd, b), 0n);
  const [sn, sd] = halfOfShiftedX([xn, xd]);
  const root = mod(yn * sd * inverse(8n * yd * sn, b), b);
  assert.equal(mod(root * root + 1n, b), 0n);
  return root;
}

function twoRootAtNegativeNode(shifted, H) {
  let odd = H;
  while (odd % 2n === 0n) odd /= 2n;
  const [[xn, xd]] = shifted;
  assert.equal(gcd(xd, odd), 1n);
  assert.equal(mod(xn * xn + 4n * xn * xd + 8n * xd * xd, odd), 0n);
  const [sn, sd] = halfOfShiftedX([xn, xd]);
  const root = mod(sn * inverse(sd, odd) + sd * inverse(sn, odd), odd);
  assert.equal(mod(root * root - 2n, odd), 0n);
  return root;
}

// Solve Hx²+(H−N)y²=N by multiplying (c+id)(x+iy)=1+iy, with c²+d²=H/N.
function conicFromGaussianRatio(h, w) {
  const H = norms(h);
  const N = norms(w);
  let [c, d] = multiply(h, conjugate(w));
  if (c === H) [c, d] = [-c, -d];
  const x = N - c;
  const y = d;
  const t = c - H;
  assert.notEqual(t, 0n);
  assert.equal(H * x * x + (H - N) * y * y, N * t * t);
  return [x, y, t];
}

function threeCharacter(n) {
  const r = abs(n) % 12n;
  assert([1n, 5n, 7n, 11n].includes(r));
  return r === 1n || r === 11n ? 1 : -1;
}

const admissible = ({ v: [a, b] }) => a !== 0n && abs(a) < b && mod(a + b, 16n) === 0n;

function witnesses(index, parameters) {
  assert(admissible(parameters));
  const { shifted, v: [a, b] } = parameters;
  const K = b * b;
  const Q = (3n * K - a * a) / 2n;
  const S = Q + 3n * K;
  const U = squareRootFloor((S * S - 8n * K * K) / 2n);
  assert.equal(S * S - 2n * U * U, 8n * K * K);
  const H = (3n * b + a) / 2n;
  const T = (3n * b - a) / 2n;
  const P = (b - a) / 2n;
  const J = (b + a) / 2n;
  const rootMinusOneAtDenominator = denominatorRoot(shifted, b);
  const rootTwoAtNegativeNode = twoRootAtNegativeNode(shifted, H);
  const gaussianRoot = n => mod(U * inverse(2n * K, n), n);
  const h = gaussianNormWitness(H, gaussianRoot);
  const t = gaussianNormWitness(T, gaussianRoot);
  const poleNorm = gaussianNormWitness(b, () => rootMinusOneAtDenominator);
  const [xT, yT, lT] = conicFromGaussianRatio(h, t);
  const [xB, yB, lB] = conicFromGaussianRatio(h, poleNorm);
  const equations = [[H, J, 4n * b ** 3n], [H, a, 4n * J * J * T], [J, -a, 4n * P ** 3n]];
  const points = [[2n * b * xB, 2n * b * yB, lB], [2n * J * xT, 2n * J * yT, lT], [-2n * P, 2n * P, 1n]];
  for (const [index, [x, y, t]] of points.entries()) {
    const [A, B, C] = equations[index];
    assert.equal(A * x * x + B * y * y, C * t * t);
  }
  const coverClasses = [-H * J, -a * H, a * J];
  assert.equal(mod(coverClasses[1], 8n), 1n);
  return {
    index, a, b, K, Q, U, P, J, H, T, coverClasses, points, equations, rootMinusOneAtDenominator, rootTwoAtNegativeNode,
    threeAtNumerator: threeCharacter(a), threeAtDenominator: threeCharacter(b),
  };
}

export function prepareNormCover(index) {
  return witnesses(index, parametersForNormIndex(index));
}

if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  const index = Number(process.argv[2] ?? 29);
  assert(Number.isSafeInteger(index) && index >= 3);
  if (process.argv.includes("--hasta")) {
    const tested = [];
    for (let m = 3; m <= index; m += 2) {
      const parameters = parametersForNormIndex(m);
      if (!admissible(parameters)) continue;
      witnesses(m, parameters);
      tested.push(m);
    }
    console.log(JSON.stringify({ tested, conicsPerIndex: 3, modularRootsPerIndex: 2 }));
  } else {
    const data = prepareNormCover(index);
    console.log(JSON.stringify({
      index, threeAtNumerator: data.threeAtNumerator, threeAtDenominator: data.threeAtDenominator,
      threeRationalConics: data.points.length, rootMinusOneAtDenominator: data.rootMinusOneAtDenominator,
      rootTwoAtNegativeNode: data.rootTwoAtNegativeNode,
      ...(process.argv.includes("--detalles") ? data : {}),
    }, (_, v) => typeof v === "bigint" ? String(v) : v));
  }
}
