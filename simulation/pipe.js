// Both models solve the same fully developed radial problem. Left and right
// are display regions, not separate physical domains joined at an interface.
function pipeSolver(data) {
    const {n,steps,dt,forcing,models}=data;
    const full=Float64Array.from(data.init), reduced=new Float64Array(n);
    const states=models.map(m=>Float64Array.from(m.init));
    const mass=new Float64Array(n), upper=new Float64Array(n), inv=new Float64Array(n);
    // Factor the constant backward Euler tridiagonal matrix once.
    for(let i=0;i<n;i++){
        mass[i]=(i||1/6)/(n*n);
        const left=i?dt*(i-.5):0, right=dt*(i+.5);
        inv[i]=1/(mass[i]+left+right-left*(upper[i-1]||0));
        upper[i]=right*inv[i];
    }
    let tick=0;
    function advance(){
        const g=forcing[tick];
        tick=(tick+1)%steps;
        for(let i=0;i<n;i++){
            const previous=i?dt*(i-.5)*full[i-1]:0;
            full[i]=(mass[i]*(full[i]+dt*g)+previous)*inv[i];
        }
        for(let i=n-2;i>=0;i--) full[i]+=upper[i]*full[i+1];
        // Advance all four tiny systems to keep the phase when changing rank.
        models.forEach(({decay,drive},j)=>{
            const a=states[j];
            for(let k=0;k<a.length;k++) a[k]=decay[k]*a[k]+drive[k]*g;
        });
        return g;
    }
    function reconstruct(rank){
        const {basis}=models[rank-1], a=states[rank-1];
        reduced.fill(0);
        for(let k=0;k<rank;k++)
            for(let i=0;i<n;i++) reduced[i]+=basis[k][i]*a[k];
        let error=0,ref=0;
        for(let i=0;i<n;i++){
            error+=mass[i]*(full[i]-reduced[i])**2;
            ref+=mass[i]*full[i]**2;
        }
        return Math.sqrt(error/ref);
    }
    function speed(field,r){
        const x=n*Math.abs(r), i=Math.floor(x);
        if(i>=n) return 0;
        return (field[i]+(x-i)*((field[i+1]||0)-field[i]))/data.maximum;
    }
    return {advance,reconstruct,speed,full,reduced};
}
