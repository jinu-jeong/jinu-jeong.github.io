// Run with node simulation/check-pipe.cjs
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const source = ['pod-data.js','pipe.js','wall.js']
    .map(name => fs.readFileSync(path.join(__dirname,name),'utf8')).join('\n');
const {pipeData, pipeSolver, wallSolver} = vm.runInNewContext(
    source+'\n;({pipeData,pipeSolver,wallSolver})'
);
const fluid = pipeSolver(pipeData);
const exact = wallSolver(pipeData.dt,189);
const demo = wallSolver(pipeData.dt,67);
assert.equal(exact.rank,189);
assert.equal(exact.modes,0);
assert.deepEqual([...exact.mesh.left.rows],[0,1,2]);
assert.deepEqual([...exact.mesh.right.rows],[0,1,2]);
assert.deepEqual(exact.mesh.left.edges.map(i=>i+32),exact.mesh.right.edges);
assert.equal(exact.mesh.left.edges.length,33);
assert.equal(demo.mesh.left.edges.length,17);
assert.deepEqual([...demo.mesh.left.rows],[0,2]);
assert.equal(demo.rank,67);
const stations=[56,44,32,20,8], traces=stations.map(()=>[]);
let maxError=0, minPeak=Infinity, maxPeak=0;
for(let i=0;i<5*pipeData.steps;i++){
    fluid.advance();
    const error=fluid.reconstruct(2);
    exact.advance(fluid.full,fluid.full);
    demo.advance(fluid.full,fluid.reduced);
    exact.reconstruct();
    demo.reconstruct();
    if(i>demo.lag*64) assert.ok(exact.error()<1e-9);
    if(i<4*pipeData.steps) continue;
    assert.ok(error<.03);
    stations.forEach((j,k)=>traces[k].push(j<32?demo.reduced[j]:demo.full[j]));
    for(const layer of demo.fom) assert.ok(Math.max(...layer)>.05);
    assert.notEqual(demo.fom[0][48],demo.fom[1][48]);
    assert.notEqual(demo.fom[1][48],demo.fom[2][48]);
    const peak=Math.max(...demo.full.map(Math.abs));
    maxPeak=Math.max(peak,maxPeak);
    minPeak=Math.min(peak,minPeak);
    maxError=Math.max(maxError,demo.error());
}
assert.ok(maxPeak<1 && maxError<.05);
const peaks=traces.map(a=>a.indexOf(Math.max(...a)));
const swings=traces.map(a=>Math.max(...a)-Math.min(...a));
for(let k=1;k<stations.length;k++){
    const delay=(peaks[k]-peaks[k-1]+pipeData.steps)%pipeData.steps;
    assert.ok(Math.abs(delay-demo.lag*(stations[k-1]-stations[k]))<3);
}
assert.ok(swings[0]>.5 && Math.abs(swings[4]/swings[0]-1)<.05);
console.log({peaks,swings,maxError});
