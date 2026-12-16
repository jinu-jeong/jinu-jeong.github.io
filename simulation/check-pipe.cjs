// Exercise the actual browser WASM, including the shared MD memory.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const bytes = vm.runInNewContext(fs.readFileSync(path.join(__dirname,'model.js'),'utf8')+';modelBytes');
const m = new WebAssembly.Instance(new WebAssembly.Module(Buffer.from(bytes,'base64'))).exports;
m.init();
m.cg_step(50);
const ptr=m.pipe_configure(2,67);
const memory=m.memory.buffer;
const field=offset=>Array.from({length:4},(_,i)=>new Float64Array(memory,ptr+8*65*(offset+i),65));
const full=field(0), reduced=field(4);
const steps=m.pipe_steps(), stations=[56,44,32,20,8], traces=stations.map(()=>[]);
assert.equal(m.pipe_dofs(),252);
assert.equal(steps,240);
assert.ok(Math.abs(m.pipe_lag()-2.24552678755)<1e-9);
let maxError=0;
for(let i=0;i<steps;i++){
    m.pipe_advance(1);
    assert.ok(m.pipe_fluid_error()<.03);
    assert.equal(m.pipe_velocity(32,1),0);
    stations.forEach((j,k)=>traces[k].push((j<32?reduced:full)[3][j]));
    for(const layer of full){
        assert.equal(layer[0],0);
        assert.equal(layer[64],0);
        const peak=Math.max(...layer);
        assert.ok(peak>.05 && peak<1);
    }
    for(let j=1;j<4;j++) assert.notEqual(full[j-1][48],full[j][48]);
    maxError=Math.max(maxError,m.pipe_wall_error());
}
assert.ok(maxError<.05);
const peaks=traces.map(a=>a.indexOf(Math.max(...a)));
const swings=traces.map(a=>Math.max(...a)-Math.min(...a));
for(let k=1;k<stations.length;k++){
    const delay=(peaks[k]-peaks[k-1]+steps)%steps;
    assert.ok(Math.abs(delay-m.pipe_lag()*(stations[k-1]-stations[k]))<3);
}
assert.ok(swings[0]>.4 && Math.abs(swings[4]/swings[0]-1)<.05);
// Each reduced step adds exactly one coordinate, with five modal DOFs.
const order=new Uint32Array(memory,m.pipe_node_order(),4*65);
const thresholds=Array.from(order).filter((_,i)=>i%65!==0 && i%65!==64);
assert.equal(thresholds.filter(t=>t===19).length,14);
for(let d=251;d>=19;d--){
    assert.equal(thresholds.filter(t=>t<=d).length,d-5);
    m.pipe_configure(2,d);
    m.pipe_advance(7);
    assert.ok(m.pipe_wall_error()<.3 && m.pipe_fluid_error()<.03);
    assert.equal(memory,m.memory.buffer);
}
m.pipe_configure(2,19);
let minimumError=0;
for(let i=0;i<steps;i++){
    m.pipe_advance(1);
    minimumError=Math.max(minimumError,m.pipe_wall_error());
}
// Original seven-station CMS result over a complete cycle.
assert.ok(Math.abs(minimumError-.24852468084568752)<1e-9);
for(const rank of [1,2,3,4,5]){
    m.pipe_configure(rank,251);
    assert.ok(Number.isFinite(m.pipe_wall_error()) && Number.isFinite(m.pipe_fluid_error()));
}
m.pipe_configure(5,252);
for(let i=0;i<steps;i++){
    m.pipe_advance(1);
    assert.equal(m.pipe_wall_error(),0);
    assert.equal(m.pipe_fluid_error(),0);
    assert.deepEqual(full,reduced);
}
assert.equal(memory,m.memory.buffer);
m.cg_step(4);
assert.ok(Number.isFinite(m.advance(4)));
console.log({peaks,swings,maxError});
