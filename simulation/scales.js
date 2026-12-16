function cellProjection(c,s){
    return (x,y,z,out=[])=>{
        const d=x*s+z*c;
        out[0]=230+231*(x*c-z*s);
        out[1]=179+231*(.38*d-.925*y);
        out[2]=.925*d+.38*y;
        return out;
    };
}

function drawCellEdges(ctx,project,front){
    ctx.strokeStyle=front?'#234ac799':'#234ac74d';
    ctx.lineWidth=1.4;ctx.beginPath();
    for(let k=0;k<3;k++) for(const a of [-.5,.5]) for(const b of [-.5,.5]){
        if((a+b>0)!==front) continue;
        const p=[0,0,0];p[(k+1)%3]=a;p[(k+2)%3]=b;p[k]=-.5;
        ctx.moveTo(...project(...p).slice(0,2));p[k]=.5;
        ctx.lineTo(...project(...p).slice(0,2));
    }
    ctx.stroke();
}

// The continuum model has its own playback clock.
function runPanel(id, render) {
    const el=document.getElementById(id), ctx=el.getContext('2d');
    let visible=false, frame, last, next;
    function update(now) {
        frame=requestAnimationFrame(update);
        if (now+.5<next) return;
        next+=1000/30;
        if (next<now) next=now+1000/30;
        render(ctx,Math.min(100,Math.max(0,now-last)));
        last=now;
    }
    function refresh(){
        cancelAnimationFrame(frame);
        last=next=performance.now();
        if(visible && !document.hidden && !paused) frame=requestAnimationFrame(update);
    }
    new ResizeObserver(()=>{
        const factor=Math.min(2,el.clientWidth*devicePixelRatio/920);
        el.width=Math.round(920*factor);
        el.height=Math.round(330*factor);
        ctx.scale(el.width/920,el.height/330);
        render(ctx,0);
    }).observe(el);
    new IntersectionObserver(([e])=>{visible=e.isIntersecting;refresh();}).observe(el);
    document.addEventListener('visibilitychange',refresh);
    document.addEventListener('playback',refresh);
    return ()=>render(ctx,0);
}

function bulkPanel(md, ptr) {
    const n=md.cg_count(), box=md.cg_box();
    const xyz=new Float32Array(md.memory.buffer,ptr,n*3);
    const beads=Array.from({length:n},()=>[0,0,0]);
    const sprite=document.createElement('canvas');
    sprite.width=sprite.height=64;
    const pen=sprite.getContext('2d');
    const fill=pen.createRadialGradient(21,17,0,32,32,31);
    ['#fff','#85deff','#397ee1','#142f94'].forEach((c,i)=>fill.addColorStop(i/3,c));
    pen.fillStyle=fill;
    pen.beginPath();pen.arc(32,32,31,0,Math.PI*2);pen.fill();
    const el=document.getElementById('bulk'), ctx=el.getContext('2d');
    return (time,resize=false)=>{
        if(resize){
            const factor=Math.min(2,el.clientWidth*devicePixelRatio/460);
            el.width=Math.round(460*factor);
            el.height=Math.round(450*factor);
            ctx.scale(el.width/460,el.height/450);
        }
        const angle=Math.PI/4+.13*Math.sin(time/960), c=Math.cos(angle),s=Math.sin(angle);
        const project=cellProjection(c,s);
        ctx.clearRect(0,0,460,450);
        drawCellEdges(ctx,project,false);
        for(let i=0;i<n;i++) project(xyz[3*i]/box-.5,xyz[3*i+1]/box-.5,xyz[3*i+2]/box-.5,beads[i]);
        beads.sort((a,b)=>a[2]-b[2]);
        for(const [x,y,z] of beads){
            const r=11.6+2*z;
            ctx.globalAlpha=Math.min(1,.78+.44*z);
            ctx.drawImage(sprite,x-r,y-r,2*r,2*r);
        }
        ctx.globalAlpha=1;
        drawCellEdges(ctx,project,true);
    };
}

function flowPanel(md){
    const rank=document.querySelector('#modes'), dofs=document.querySelector('#cms');
    const fluidError=document.querySelector('#pod-error'), solidError=document.querySelector('#wall-error');
    const total=md.pipe_dofs(), steps=md.pipe_steps();
    const fullFluid=()=>+rank.value===5;
    let wall,phase=0;
    function settle(){
        const retained=+dofs.value, fullOrder=retained===total;
        const ptr=md.pipe_configure(+rank.value,retained);
        // WASM exposes two contiguous fields, each with four 65-node rows.
        const field=offset=>Array.from({length:4},(_,i)=>
            new Float64Array(md.memory.buffer,ptr+8*65*(offset+i),65));
        // The solver owns the ordering. Draw only active stations on the
        // reduced cut face, with local subdivisions for interior corrections.
        const order=new Uint32Array(md.memory.buffer,md.pipe_node_order(),4*65);
        const rows=[0,1,2,3], edges=[0], divisions=[], nodes=[];
        for(let i=1;i<=32;i++){
            const active=rows.filter(l=>order[l*65+i]<=retained);
            if(!active.length) continue;
            edges.push(i);
            const split=active.length>1;
            divisions[i]=rows.filter(l=>l===0 || l===3 ||
                (split && active.includes(l)));
            for(const l of active) nodes.push([i,l]);
        }
        const mesh={
            left:{edges,rows:divisions[edges[1]],divisions,nodes},
            right:{edges:Array.from({length:33},(_,i)=>32+i),rows}
        };
        wall={rank:retained,fullOrder,mesh,fom:field(0),cms:field(4)};
        document.querySelector('#fluid-rank').textContent=fullFluid()?'FOM · 64':'POD · '+rank.value;
        rank.setAttribute('aria-valuetext',fullFluid()?'Full fluid model':rank.value+' POD modes');
        document.querySelector('#comparison-title').textContent=wall.fullOrder && fullFluid()
            ? 'Full model' : wall.fullOrder ? 'Full solid model' : 'Reduced order model';
        document.querySelector('#solid-rank').textContent=wall.rank+' / '+total;
        document.querySelector('#saved-dofs').textContent=wall.fullOrder
            ? '0 DOFs removed · CMS off'
            : (total-wall.rank)+' DOFs removed · 5 fixed-interface modes';
        dofs.setAttribute('aria-valuetext',wall.rank+' retained, '+(total-wall.rank)+' removed');
    }
    settle();
    const particles=Array.from({length:19},(_,i)=>
        Array.from({length:9},(_,j)=>((j+i*.618)%9)/9));
    const water=['#264abd','#139ccb','#23c5ae','#f1cf45','#f15b32'];
    const shell=['#263d8c','#366aca','#45a8ea','#61e4df','#f1de79'];
    function palette(stops){
        const rgb=stops.map(c=>c.slice(1).match(/../g).map(v=>parseInt(v,16)));
        const table=Array.from({length:256},(_,j)=>{
            const t=j*4/255, i=Math.min(3,Math.floor(t));
            return 'rgb('+rgb[i].map((x,k)=>Math.round(x+(rgb[i+1][k]-x)*(t-i)))+')';
        });
        return v=>table[Math.max(0,Math.min(255,Math.round(v*255)))];
    }
    const fluidColor=palette(water),solidColor=palette(shell);
    const peak=document.querySelector('#peak-wall');
    let elapsed=0;
    function display(el,value){
        if(el.textContent!==value) el.textContent=value;
    }
    let shade;
    const redraw=runPanel('pipe',(ctx,dt)=>{
        phase+=dt*steps/4500;
        const count=Math.floor(phase);
        if(count) md.pipe_advance(count);
        phase-=count;
        if(!shade){
            shade=ctx.createLinearGradient(0,-82,0,82);
            shade.addColorStop(0,'#7193cc');shade.addColorStop(.5,'#f3faff');shade.addColorStop(1,'#7193cc');
        }
        // Sample diagnostics at 5 Hz and immediately after a control change.
        elapsed+=dt;
        if(!dt || elapsed>=200){
            elapsed=0;
            display(fluidError,(100*md.pipe_fluid_error()).toFixed(2)+'%');
            display(solidError,(100*md.pipe_wall_error()).toFixed(3)+'%');
            let max=0;
            for(const d of wall.fom[3]) max=Math.max(max,Math.abs(d));
            display(peak,max.toFixed(2));
        }
        ctx.clearRect(0,0,920,330);
        ctx.save();
        ctx.translate(0,165);
        const pi=Math.PI, start=82, span=756, cut=pi*.35;
        const x=i=>start+span*i/64;
        // Oblique projection of inner and outer cylinders. Clip the front
        // sector so the velocity plane remains visible through the opening.
        function point(i,a,r){return [x(i)+.39*r*Math.cos(a),r*Math.sin(a)];}
        function poly(points,fill,stroke='#193d7a88',width=.7){
            ctx.beginPath();
            for(const p of points) ctx.lineTo(...p);
            ctx.closePath();ctx.fillStyle=fill;ctx.fill();
            ctx.strokeStyle=stroke;ctx.lineWidth=width;ctx.stroke();
        }
        const velocity=md.pipe_velocity;
        const bore=82, layerWidth=12.3; // thickness x3, displacement x100
        function section(lo,hi,layers){
            const radial=(k,i)=>bore+layerWidth*k+bore*.20*layers[k][i];
            const radius=i=>radial(0,i);
            const outer=i=>radial(3,i);
            // Far half of the lumen.
            for(let i=lo;i<hi;i++){
                const r=radius(i),s=radius(i+1);
                poly([[x(i),-r],[x(i+1),-s],[x(i+1),s],[x(i),r]],shade,'#9db9d388');
            }
            // No-slip radial profiles with advected leftward tracers.
            ctx.lineCap='round';
            for(let j=0;j<19;j++){
                const r=(j-9)/10;
                const ramp=ctx.createLinearGradient(x(lo),0,x(hi),0);
                for(let k=lo;k<=hi;k+=2)
                    ramp.addColorStop((k-lo)/(hi-lo),fluidColor(velocity(k,r)));
                ctx.strokeStyle=ramp;
                ctx.globalAlpha=.59;ctx.lineWidth=3;
                ctx.beginPath();
                for(let i=lo;i<=hi;i++) ctx.lineTo(x(i),r*radius(i));
                ctx.stroke();ctx.globalAlpha=1;
                for(const t of particles[j]){
                    if(t*64<lo || t*64>=hi) continue;
                    const i=Math.floor(t*64), f=t*64-i;
                    const y=r*((1-f)*radius(i)+f*radius(i+1));
                    const xx=start+span*t, v=velocity(t*64,r);
                    ctx.lineWidth=4.5;ctx.beginPath();ctx.moveTo(xx,y);
                    ctx.lineTo(Math.min(x(hi),xx+7+16*v),y);ctx.stroke();
                }
            }
            const {edges,rows,divisions,nodes}=lo===0?wall.mesh.left:wall.mesh.right;
            for(let k=edges.length-1;k>0;k--){
                const i=edges[k-1],end=edges[k];
                const boundaries=divisions?divisions[end]:rows;
                const color=solidColor(Math.abs(layers[3][i]+layers[3][end])/2);
                for(const sign of [-1,1]){
                    const a=sign*cut;
                    poly([point(i,sign*pi/2,outer(i)),point(end,sign*pi/2,outer(end)),
                        point(end,a,outer(end)),point(i,a,outer(i))],color,'#1b41868c');
                    for(let j=1;j<boundaries.length;j++){
                        const p=boundaries[j-1],q=boundaries[j];
                        const u=(layers[p][i]+layers[p][end]+layers[q][i]+layers[q][end])/4;
                        const pts=[point(i,a,radial(q,i)),point(end,a,radial(q,end)),
                            point(end,a,radial(p,end)),point(i,a,radial(p,i))];
                        poly(pts,solidColor(Math.abs(u)),'#19355c',.92);
                        poly(pts,j===1?'#ffffff32':'#16348513','#18347088',.55);
                    }
                }
            }
            if(nodes && !wall.fullOrder){
                ctx.fillStyle='#102d6c';
                ctx.beginPath();
                for(const [i,l] of nodes) for(const sign of [-1,1]){
                    const [x,y]=point(i,sign*cut,radial(l,i));
                    ctx.moveTo(x+1.45,y);
                    ctx.arc(x,y,1.45,0,2*pi);
                }
                ctx.fill();
                return;
            }
            for(const row of rows.slice(1,-1)){
                for(const sign of [-1,1]){
                    ctx.beginPath();
                    for(let i=lo;i<=hi;i++) ctx.lineTo(...point(i,sign*cut,radial(row,i)));
                    ctx.strokeStyle='#102d6c';ctx.lineWidth=1.65;ctx.stroke();
                }
            }
        }
        for(let j=0;j<particles.length;j++){
            const r=(j-9)/10;
            particles[j].forEach((t,i)=>{
                const v=velocity(t*64,r);
                particles[j][i]=(t-dt*.00024*v+1)%1;
            });
        }
        function rim(i,from,to){
            // Axisymmetry has no circumferential DOFs. Draw continuous arcs.
            const {rows}=i===0?wall.mesh.left:wall.mesh.right;
            for(let j=1;j<rows.length;j++){
                const r=bore+layerWidth*rows[j-1],s=bore+layerWidth*rows[j];
                ctx.beginPath();
                ctx.ellipse(x(i),0,.39*s,s,0,from,to);
                ctx.ellipse(x(i),0,.39*r,r,0,to,from,true);
                ctx.closePath();
                ctx.fillStyle='#c5e0fb';ctx.fill();
                ctx.strokeStyle='#193d7a';ctx.lineWidth=1;ctx.stroke();
            }
        }
        rim(64,cut,2*pi-cut);
        section(32,64,wall.fom);
        section(0,32,wall.cms);
        ctx.save();ctx.translate(start,0);ctx.scale(.39*bore,bore);
        const disk=ctx.createRadialGradient(0,0,0,0,0,1);
        for(let i=0;i<=32;i++) disk.addColorStop(i/32,fluidColor(velocity(0,i/32)));
        ctx.fillStyle=disk;ctx.beginPath();ctx.arc(0,0,1,0,2*pi);ctx.fill();ctx.restore();
        rim(0,cut,2*pi-cut);
        ctx.setLineDash([5,5]);ctx.lineWidth=1.5;ctx.strokeStyle='#152958';
        ctx.beginPath();ctx.moveTo(460,-135);ctx.lineTo(460,135);ctx.stroke();
        ctx.restore();
    });
    // Coalesce pointer events during a drag. Keep the common cycle phase.
    let pending;
    for(const control of [rank,dofs]) control.addEventListener('input',()=>{
        cancelAnimationFrame(pending);
        pending=requestAnimationFrame(()=>{settle();redraw();});
    });
}

// Cache layout measurements and track the projected edges during rotation.
function connectScales() {
    const panel=document.querySelector('.scales');
    let links=[], lastTime=0;
    const svg=panel.querySelector('.zoom-links');
    const scenes=Array.from(panel.querySelectorAll('.scene'));
    function layout() {
        const rect=svg.getBoundingClientRect();
        const [atoms,bulk,pipe]=scenes.map(scene=>{
            const {left,top,width,height}=scene.getBoundingClientRect();
            return (x,y)=>[left-rect.left+x*width,top-rect.top+y*height];
        });

        links=[];
        function link(source,detail,x,y,size){
            const [left,top]=source(x,y);
            const vertical=source===pipe;
            const right=source(x+size,y)[0];
            const bottom=vertical ? top+right-left : source(x,y+size)[1];
            const p=[left,top], q=vertical?[right,top]:[left,bottom];
            links.push((group,project)=>{
                const anchor=(x,y,z)=>{
                    const [u,v]=project(x,y,z);
                    return detail(u/460,v/450);
                };
                const a=vertical ? anchor(-.5,-.5,.5) : anchor(.5,.5,-.5);
                const b=anchor(.5,-.5,-.5);
                const path='M'+p+' L'+a+' M'+q+' L'+b;
                const [beam,guide,,,start,end]=group.children;
                const corners=[a,p,q,b];
                if(vertical) corners.push(anchor(.5,-.5,.5));
                beam.setAttribute('points',corners.join(' '));
                guide.setAttribute('d',path);
                start.setAttribute('transform','translate('+a+')');
                end.setAttribute('transform','translate('+b+')');
            });
            const box='x="'+left+'" y="'+top+'" width="'+(right-left)+'" height="'+(bottom-top)+'" rx="3"';
            return `
                <g>
                    <polygon class="beam"/><path class="guide"/>
                    <rect class="halo" ${box}/><rect class="focus" ${box}/>
                    <circle class="anchor" r="3.2"/><circle class="anchor" r="3.2"/>
                </g>`;
        }
        svg.innerHTML=link(pipe,bulk,.44,.406,.13)+link(bulk,atoms,.235,.32,.18);
        update(lastTime);
    }
    function update(time){
        lastTime=time;
        const angle=Math.PI/4+.13*Math.sin(time/960);
        const project=cellProjection(Math.cos(angle),Math.sin(angle));
        links.forEach((move,i)=>move(svg.children[i],project));
    }
    const observer=new ResizeObserver(layout);
    for(const el of [panel,...scenes]) observer.observe(el);
    window.addEventListener('resize',layout);
    return update;
}
const updateZoom=connectScales();
