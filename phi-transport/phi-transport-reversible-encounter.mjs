// Strict first-encounter microstate accounting on a six-coordinate Q6 cell.
// Run: node phi-transport-reversible-encounter.mjs
// This is a finite reversible control, not a model of general relativity.
// The cube is a local six-coordinate cell, with no assumed physical potential.

import assert from 'node:assert/strict';

const DIMENSIONS = 6;
const SOURCE_MASK = 0b000111; // 3D address in the middle of the 6D cell

function enumeratePermutations(values) {
  const out = [];
  const explore = (prefix, remaining) => {
    if (!remaining.length) { out.push(prefix); return; }
    for (let i = 0; i < remaining.length; i++) {
      explore([...prefix, remaining[i]],
        [...remaining.slice(0, i), ...remaining.slice(i + 1)]);
    }
  };
  explore([], values);
  return out;
}

const paths = enumeratePermutations(Array.from({length: DIMENSIONS}, (_, i) => i));
const visit = path => path.slice(0, 3).reduce((mask, axis) => mask | (1 << axis), 0) === SOURCE_MASK;
const pathKey = path => path.join('');

// Reversible source-probe collision gate, acting only on paths that *already*
// reach the source: it records a contact in a persistent m-state source register
// and permutes two subsequent outgoing channels when the old register is even.
// This is a permutation of FULL (probe route, source register) microstates.
// Nothing is created, erased, or postselected.
function forward(path, sourceRegister, m) {
  if (!visit(path)) return {path: path.slice(), sourceRegister};
  const next = path.slice();
  if (sourceRegister % 2 === 0) [next[3], next[4]] = [next[4], next[3]];
  return {path: next, sourceRegister: (sourceRegister + 1) % m};
}

function backward(path, sourceRegister, m) {
  if (!visit(path)) return {path: path.slice(), sourceRegister};
  const previousRegister = (sourceRegister + m - 1) % m;
  const previous = path.slice();
  if (previousRegister % 2 === 0)
    [previous[3], previous[4]] = [previous[4], previous[3]];
  return {path: previous, sourceRegister: previousRegister};
}

assert.equal(paths.length, 720);
assert.equal(new Set(paths.map(pathKey)).size, paths.length);
const visited = paths.filter(visit).length;
assert.equal(visited, 36); // 3! 3!: order first and last three moves
assert.equal(visited / paths.length, 0.05);

const results = [];
for (const m of [1, 2, 3, 4, 8]) {
  const outputMicrostates = new Set();
  const fixedInputOutputs = new Set();
  let observedContacts = 0;
  let changedProbeRoutes = 0;
  let fixedPreparedContacts = 0;
  let fixedAfterContactRegisterOne = 0;
  let uniformPostselectedContacts = 0;
  let uniformPostselectedSize = 0;

  for (const path of paths) {
    const fixed = forward(path, 0, m);
    fixedInputOutputs.add(`${pathKey(fixed.path)}|${fixed.sourceRegister}`);
    if (visit(fixed.path)) fixedPreparedContacts++;
    if (fixed.sourceRegister === 1) fixedAfterContactRegisterOne++;
    for (let s = 0; s < m; s++) {
      const transformed = forward(path, s, m);
      const restored = backward(transformed.path, transformed.sourceRegister, m);
      assert.deepEqual(restored, {path, sourceRegister: s});
      assert.equal(visit(transformed.path), visit(path));
      if (pathKey(transformed.path) !== pathKey(path)) changedProbeRoutes++;
      const key = `${pathKey(transformed.path)}|${transformed.sourceRegister}`;
      assert.ok(!outputMicrostates.has(key), 'Forward gate is not injective');
      outputMicrostates.add(key);
      if (visit(transformed.path)) observedContacts++;
      // A postselected final memory value cannot be mistaken for dynamics.
      if (transformed.sourceRegister === 0) {
        uniformPostselectedSize++;
        if (visit(transformed.path)) uniformPostselectedContacts++;
      }
    }
  }
  assert.equal(outputMicrostates.size, m * paths.length);
  assert.equal(observedContacts, m * visited);
  assert.equal(fixedInputOutputs.size, paths.length);
  assert.equal(fixedPreparedContacts, visited);
  assert.equal(uniformPostselectedSize, paths.length);
  assert.equal(uniformPostselectedContacts, visited);
  if (m >= 2) assert.equal(fixedAfterContactRegisterOne, visited);

  const naiveTotal = paths.length + (m - 1) * visited;
  const naiveContactProbability = m * visited / naiveTotal;
  const p = visited / paths.length;
  const recordBits = m >= 2 ? -p * Math.log2(p) - (1-p) * Math.log2(1-p) : 0;
  results.push({
    m, paths: paths.length, hitPaths: visited,
    naiveExtraOutcomeTotal: naiveTotal,
    naiveHitProbability: naiveContactProbability,
    naiveEntropyPotential: -Math.log(naiveTotal / paths.length),
    reversibleJointInputs: m * paths.length,
    reversibleJointOutputs: outputMicrostates.size,
    actualHitProbability: observedContacts / outputMicrostates.size,
    preparedSourceDistinctOutputs: fixedInputOutputs.size,
    preparedSourceHitProbability: fixedPreparedContacts / fixedInputOutputs.size,
    uniformPostselectedHitProbability: uniformPostselectedContacts / uniformPostselectedSize,
    reversibleScatteredRoutes: changedProbeRoutes,
    preparedSourceEncounterMemoryBits: recordBits,
    exactInverseForAllInputs: true
  });
}

console.log('REVERSIBLE_ENCOUNTER '+JSON.stringify({
  sourceMask: SOURCE_MASK, dimension: DIMENSIONS, hitPaths: visited,
  interpretation: 'Exact finite bijection on ordered routes and persistent source register',
  results
}));

// Stronger abstract null (independent of this choice of collision map): any
// bijection of P x S preserves the uniform probability measure. If the source
// has m genuine states prior to encounter, *both* hit and miss histories carry
// m states in a joint-state count. The selectively added (m-1) hit labels in
// the naive partition are an extra boundary constraint/weight, not an output
// of an invertible gate. Reversible nonuniform ensembles can still have real
// scattering; the null does NOT forbid all emergent forces.
