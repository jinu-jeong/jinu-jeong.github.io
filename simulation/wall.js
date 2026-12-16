// Two radial elements, 64 axial intervals. Scalar axisymmetric radial motion
// with fixed ends, lumped mass, hoop stiffness and axial prestress. Units nm/Pa.
function wallSolver(dt, dofs = 67) {
    const fullOrder=dofs===189;
    const modes=fullOrder?0:5;
    const n=64, radius=5e-7, thickness=5e-8, length=4e-6;
    const step=dt*radius**2/1e-6;
    const inertia=1200*thickness*1e-9/step**2;
    const hoop=8e6*thickness*1e-9/radius**2;
    const tension=.04*1e-9/(length/n)**2;
    const damping=.16*Math.sqrt(inertia*hoop);
    const radial=8e6*1e-9/(thickness/2);
    const weights=[.25,.5,.25];
    const vector=()=>new Float64Array(n+1);
    // Orthonormal sine transform diagonalizes the axial stencil. All 63
    // axial harmonics are retained in both models, including both surfaces.
    const sine=Array.from({length:n-1},(_,k)=>vector().map((_,i)=>
        Math.sqrt(2/n)*Math.sin(Math.PI*(k+1)*i/n)));
    function transform(input,out){
        for(let k=0;k<n-1;k++){
            let a=0;
            const row=sine[k];
            for(let i=1;i<n;i++) a+=row[i]*input[i];
            out[k+1]=a;
        }
    }
    function component(k){
        const axial=hoop+4*tension*Math.sin(Math.PI*k/(2*n))**2;
        const K=[[radial+axial/4,-radial,0],
                 [-radial,2*radial+axial/2,-radial],
                 [0,-radial,radial+axial/4]];
        const basis=[[1,0,0],[0,1,0],[0,0,1]];
        const r=basis.length;
        const lower=Array.from({length:r},()=>new Float64Array(r));
        for(let i=0;i<r;i++) for(let j=0;j<=i;j++){
            let a=0;
            for(let p=0;p<3;p++){
                a+=basis[i][p]*weights[p]*(inertia+damping)*basis[j][p];
                for(let q=0;q<3;q++) a+=basis[i][p]*K[p][q]*basis[j][q];
            }
            for(let l=0;l<j;l++) a-=lower[i][l]*lower[j][l];
            lower[i][j]=i===j?Math.sqrt(a):a/lower[j][j];
        }
        const old=new Float64Array(3),rhs=new Float64Array(r);
        return (pressure,displacement)=>{
            rhs.fill(0);
            for(let p=0;p<3;p++){
                const u=displacement[p][k];
                const f=(p===0?pressure:0)+weights[p]*((2*inertia+damping)*u-inertia*old[p]);
                old[p]=u;
                for(let j=0;j<r;j++) rhs[j]+=basis[j][p]*f;
            }
            for(let j=0;j<r;j++){
                for(let l=0;l<j;l++) rhs[j]-=lower[j][l]*rhs[l];
                rhs[j]/=lower[j][j];
            }
            for(let j=r-1;j>=0;j--){
                for(let l=j+1;l<r;l++) rhs[j]-=lower[l][j]*rhs[l];
                rhs[j]/=lower[j][j];
            }
            for(let p=0;p<3;p++){
                let u=0;
                for(let j=0;j<r;j++) u+=basis[j][p]*rhs[j];
                displacement[p][k]=u;
            }
        };
    }
    function system(){
        const solve=sine.map((_,i)=>component(i+1));
        const pressure=vector(), load=vector(), state=weights.map(vector);
        const layers=weights.map(vector);
        function advance(line){
            for(let i=1;i<n;i++) pressure[i]=line.sample(i);
            transform(pressure,load);
            for(let i=1;i<n;i++) solve[i-1](load[i],state);
        }
        function reconstruct(){
            for(let p=0;p<3;p++) transform(state[p],layers[p]);
            return layers;
        }
        return {advance,reconstruct,layers};
    }
    // Retain a symmetric set of inner/outer surface nodes, including the
    // comparison plane. End rings are fixed and carry no dynamic DOFs.
    const intervals=fullOrder?n:(dofs-modes)/2+1;
    if(!Number.isInteger(intervals) || intervals%2 || intervals<2 || intervals>n)
        throw new RangeError('Invalid number of retained surface intervals');
    const rings=Array.from({length:intervals+1},(_,j)=>Math.round(n*j/intervals));

    function reducedSystem(){
        // Linear interpolation restricts the surface traces. Solve the middle
        // row's static constraint equation for each retained surface shape.
        const inv=vector(),off=tension/2;
        for(let i=1;i<n;i++)
            inv[i]=1/(2*radial+hoop/2+2*off-off*off*inv[i-1]);
        const basis=[];
        for(let j=1;j<intervals;j++){
            const surface=vector(), middle=vector();
            const a=rings[j-1], b=rings[j], c=rings[j+1];
            for(let i=a;i<=b;i++) surface[i]=(i-a)/(b-a);
            for(let i=b;i<=c;i++) surface[i]=(c-i)/(c-b);
            for(let i=1;i<n;i++)
                middle[i]=(radial*surface[i]+off*middle[i-1])*inv[i];
            for(let i=n-2;i>0;i--) middle[i]+=off*inv[i]*middle[i+1];
            basis.push([surface,middle,vector()],[vector(),middle,surface]);
        }
        // Fixed-interface vibration modes are independent of the slider.
        for(let k=0;k<modes;k++) basis.push([vector(),sine[k],vector()]);
        const row=()=>new Float64Array(dofs);
        const mass=Array.from({length:dofs},row);
        const lower=Array.from({length:dofs},row);
        // Project the original 189-DOF operator, then factor it once per mesh.
        for(let i=0;i<dofs;i++){
            const b=basis[i], kb=weights.map(vector);
            for(let l=0;l<3;l++) for(let k=1;k<n;k++){
                const u=b[l][k];
                kb[l][k]=weights[l]*(hoop*u+tension*(2*u-b[l][k-1]-b[l][k+1]))
                    +radial*(l===1 ? 2*u-b[0][k]-b[2][k] : u-b[1][k]);
            }
            for(let j=0;j<=i;j++){
                let m=0,a=0;
                for(let l=0;l<3;l++) for(let k=1;k<n;k++){
                    const v=basis[j][l][k];
                    m+=weights[l]*v*b[l][k];
                    a+=v*kb[l][k];
                }
                mass[i][j]=mass[j][i]=m;
                a+=(inertia+damping)*m;
                for(let k=0;k<j;k++) a-=lower[i][k]*lower[j][k];
                lower[i][j]=i===j?Math.sqrt(a):a/lower[j][j];
            }
        }
        const layers=weights.map(vector), pressure=vector(), history=row();
        let state=row(), old=row();
        function advance(line){
            for(let k=1;k<n;k++) pressure[k]=line.sample(k);
            for(let i=0;i<dofs;i++) history[i]=(2*inertia+damping)*state[i]-inertia*old[i];
            const rhs=old;
            for(let i=0;i<dofs;i++){
                let f=0;
                for(let k=1;k<n;k++) f+=pressure[k]*basis[i][0][k];
                for(let j=0;j<dofs;j++) f+=mass[i][j]*history[j];
                for(let j=0;j<i;j++) f-=lower[i][j]*rhs[j];
                rhs[i]=f/lower[i][i];
            }
            for(let i=dofs-1;i>=0;i--){
                for(let j=i+1;j<dofs;j++) rhs[i]-=lower[j][i]*rhs[j];
                rhs[i]/=lower[i][i];
            }
            old=state;
            state=rhs;
        }
        function reconstruct(){
            for(let l=0;l<3;l++){
                layers[l].fill(0);
                for(let i=0;i<dofs;i++) for(let k=1;k<n;k++)
                    layers[l][k]+=basis[i][l][k]*state[i];
            }
        }
        return {advance,reconstruct,layers};
    }
    // At full order solve the original equations, including every middle node.
    const fom=system(), cms=fullOrder?system():reducedSystem();
    const mesh={
        left:{edges:rings.slice(0,intervals/2+1), rows:fullOrder?[0,1,2]:[0,2]},
        right:{edges:Array.from({length:n/2+1},(_,i)=>n/2+i),rows:[0,1,2]}
    };

    // Prescribed forward characteristic of a matched thin elastic tube.
    // Each station uses the inlet history at t - distance / wave speed.
    const density=1000, speed=Math.sqrt(8e6*thickness/(2*density*radius));
    const lag=length/(speed*step*n);
    const size=Math.ceil(lag*n)+2;
    let cursor=0;
    function line(){
        const profiles=Array.from({length:size},()=>new Float64Array(64));
        const pressure=new Float64Array(size);
        function push(u){
            profiles[cursor].set(u);
            let mean=0;
            for(let j=0;j<u.length;j++) mean+=(j||1/6)*u[j];
            pressure[cursor]=density*speed*.085*2*mean/(u.length*u.length);
        }
        function sample(i,radialIndex){
            const delay=(n-i)*lag, steps=Math.floor(delay), f=delay-steps;
            const a=(cursor-steps+size)%size,b=(a+size-1)%size;
            if(radialIndex===undefined) return pressure[a]*(1-f)+pressure[b]*f;
            return profiles[a][radialIndex]*(1-f)+profiles[b][radialIndex]*f;
        }
        function velocity(i,radial){
            const j=Math.floor(radial);
            if(j>=64) return 0;
            const u=sample(i,j),v=j===63?0:sample(i,j+1);
            return u+(v-u)*(radial-j);
        }
        return {push,sample,velocity};
    }
    const reference=line(), rom=line();
    function advance(u,v){
        cursor=(cursor+1)%size;
        reference.push(u);
        rom.push(v);
        fom.advance(reference);
        cms.advance(rom);
    }
    function reconstruct(){
        fom.reconstruct();
        cms.reconstruct();
    }
    function error(){
        let sum=0,norm=0;
        for(const p of [0,2]) for(let i=1;i<n;i++){
            const u=fom.layers[p][i];
            sum+=(u-cms.layers[p][i])**2;
            norm+=u*u;
        }
        return norm?Math.sqrt(sum/norm):0;
    }
    function fluidError(){
        let sum=0,norm=0;
        for(let i=0;i<=n;i++){
            for(let j=0;j<64;j++){
                const u=reference.sample(i,j),v=rom.sample(i,j);
                const weight=(j||1/6)*(i===0 || i===n ? .5 : 1);
                sum+=weight*(u-v)**2;
                norm+=weight*u*u;
            }
        }
        return Math.sqrt(sum/norm);
    }
    return {full:fom.layers[2],reduced:cms.layers[2],fom:fom.layers,cms:cms.layers,
        reconstruct,advance,error,fluidError,rank:dofs,mesh,modes,fullOrder,reference,rom,lag};
}
