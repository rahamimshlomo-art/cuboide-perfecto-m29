import assert from "node:assert/strict";
import { mod, squareRootFloor } from "./cribar-orbita.mjs";
import { pathToFileURL } from "node:url";

const a = 11068995286373498369585544591238156764539754248715435323619730189663760960076767n;
const b = 75162233252804451310151053820982152980057276413901144694492856790423267464714433n;
const K = b * b;
const S = (9n * K - a * a) / 2n;
const U = squareRootFloor((S * S - 8n * K * K) / 2n);
assert.equal(S * S - 2n * U * U, 8n * K * K);

function inverse(value, modulus) {
  let [n, m] = [modulus, mod(value, modulus)];
  let [u, v] = [0n, 1n];
  while (m !== 0n) {
    const q = n / m;
    [n, m] = [m, n - q * m];
    [u, v] = [v, u - q * v];
  }
  assert.equal(n, 1n);
  return mod(u, modulus);
}

const norms = ([x, y]) => x * x + y * y;
const multiply = ([x, y], [u, v]) => [x * u - y * v, x * v + y * u];
const conjugate = ([x, y]) => [x, -y];
const subtract = ([x, y], [u, v]) => [x - u, y - v];
const round = (n, d) => (n < 0n ? -1n : 1n) * ((2n * (n < 0n ? -n : n) + d) / (2n * d));

function gaussianGcd(x, y) {
  while (norms(y) !== 0n) {
    const quotient = multiply(x, conjugate(y)).map(value => round(value, norms(y)));
    const next = subtract(x, multiply(quotient, y));
    assert(norms(next) < norms(y));
    [x, y] = [y, next];
  }
  return x;
}

function gaussianNormWitness(n, findRoot) {
  let odd = n;
  let powerOfTwo = [1n, 0n];
  while (odd % 2n === 0n) {
    odd /= 2n;
    powerOfTwo = multiply(powerOfTwo, [1n, 1n]);
  }
  const rho = findRoot(odd);
  assert.equal(mod(rho * rho + 1n, odd), 0n);
  const w = multiply(gaussianGcd([odd, 0n], [rho, 1n]), powerOfTwo);
  assert.equal(norms(w), n);
  return w;
}

const H = (3n * b + a) / 2n;
const T = (3n * b - a) / 2n;
const P = (b - a) / 2n;
const J = (b + a) / 2n;
const gaussianFromNorm = n => mod(U * inverse(2n * K, n), n);
const h = gaussianNormWitness(H, gaussianFromNorm);
const t = gaussianNormWitness(T, gaussianFromNorm);
const denominator = gaussianNormWitness(b, () =>
  55335448713338121712871578155917699840318404614492660702530882726293363196344640n);

// For H/N = c^2+d^2, multiply (c+id)(x+iy)=1+iy and solve the linear equations.
function conicFromGaussianRatio(w) {
  const [c, d] = multiply(h, conjugate(w));
  const N = norms(w);
  const L = c - H;
  const x = N - c;
  const y = d;
  assert.notEqual(L, 0n);
  assert.equal(H * x * x + (H - N) * y * y, N * L * L);
  return [x, y, L];
}

const [xT, yT, lT] = conicFromGaussianRatio(t);
const [xB, yB, lB] = conicFromGaussianRatio(denominator);

const conicPoints = [
  [2n * b * xB, 2n * b * yB, lB],
  [2n * J * xT, 2n * J * yT, lT],
  [-2n * P, 2n * P, 1n],
];
const equations = [
  [H, J, 4n * b ** 3n],
  [H, a, 4n * J * J * T],
  [J, -a, 4n * P ** 3n],
];
for (const [i, [x, y, z]] of conicPoints.entries()) {
  const [A, B, C] = equations[i];
  assert.equal(A * x * x + B * y * y, C * z * z);
}
if (process.argv[1] && pathToFileURL(process.argv[1]).href === import.meta.url) {
  console.log(JSON.stringify({
    rationalConicsVerified: conicPoints.length,
    ...(process.argv.includes("--detalles") ? { conicPoints, equations } : {}),
  }, (_, value) => typeof value === "bigint" ? value.toString() : value));
}

export { a, b, H, T, P, J, U, conicPoints, equations, gaussianNormWitness, inverse, multiply, conjugate, norms };
