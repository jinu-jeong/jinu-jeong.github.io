const canvas = document.querySelector('#simulation');
const surface = document.querySelector('#gpu');
let ctx;
// Match the backing store to the displayed size, up to 2x resolution.
function resize() {
    const scale = Math.min(2, canvas.clientWidth * window.devicePixelRatio / 460);
    canvas.width = Math.round(460*scale);
    canvas.height = Math.round(450*scale);
    surface.width=canvas.width;
    surface.height=canvas.height;
    ctx.setTransform(canvas.width/460,0,0,canvas.height/450,0,0);
}
const motion = matchMedia('(prefers-reduced-motion: reduce)');

const toggle=document.getElementById('playback');
let paused=motion.matches;
function setPlayback(value){
    paused=value;
    toggle.textContent=paused?'Play motion':'Pause motion';
    document.dispatchEvent(new Event('playback'));
}
setPlayback(paused);
toggle.addEventListener('click',()=>setPlayback(!paused));
motion.addEventListener('change',()=>setPlayback(motion.matches));

async function start() {
    ctx = canvas.getContext("2d");
    const bytes = Uint8Array.from(atob(modelBytes), c => c.charCodeAt(0));
    const { instance } = await WebAssembly.instantiate(bytes);
    const md = instance.exports;
    md.init();
    // Allocate history before making typed views, as memory can grow.
    const ptr=md.cg_step(50);
    const bulk = document.getElementById("bulk");
    const drawBulk = bulkPanel(md,ptr);
    flowPanel();
    md.advance(1000);
    md.advance(1000);
    const positions = new Float64Array(md.memory.buffer, md.atoms(), md.count()*3);
    let time = 0;
    const reading = document.getElementById("temperature");
    let temperatureSum = 0, samples = 0;
    function bindControl(id,unit,apply){
        const control=document.getElementById(id);
        const output=control.nextElementSibling;
        function sync(){
            const value=control.valueAsNumber;
            output.value=value+' '+unit;
            control.setAttribute('aria-valuetext',output.value);
            apply(value);
        }
        control.addEventListener('input',sync);
        sync();
    }
    bindControl('target-k','K',value=>{
        md.set_temperature(value);
        samples=temperatureSum=0;
        reading.textContent='—';
    });
    bindControl('cg-dt','fs',value=>md.set_cg_dt(value));

    const seedIds=new Uint32Array(md.memory.buffer,md.seed_ids(),5);
    const repeat=document.getElementById('reseed');
    const xyz=i=>[positions[3*i],positions[3*i+1],positions[3*i+2]];
    const delta=(a,b)=>a.map((x,k)=>x-b[k]-Math.round(x-b[k]));
    const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
    function drawSeed(project){
        const age=md.seed_age(), enabled=age<=1200;
        if(repeat.hidden !== (age!==1200)) repeat.hidden=age!==1200;
        if(!enabled) return;
        const point=p=>project(...p.map(x=>x-.5));
        ctx.save();
        ctx.lineWidth=2;
        ctx.strokeStyle='#006f84';
        ctx.setLineDash([4,4]);
        // O–O < 0.35 nm and donor O–H within 30° of O–O. Skip lines
        // crossing periodic faces rather than drawing through the whole cell.
        const selected=new Set(seedIds);
        for(const o of seedIds){
            const a=xyz(o);
            for(let j=0;j<md.count();j+=3){
                if(j===o || (selected.has(j) && j<o)) continue;
                const b=xyz(j), d=delta(b,a), d2=dot(d,d);
                if(d2>.35**2 || b.some((x,k)=>Math.abs(x-a[k])>.5)) continue;
                function donor(i,sign){
                    return [1,2].some(h=>{
                        const oh=delta(xyz(i+h),xyz(i));
                        return sign*dot(oh,d)>Math.sqrt(.75*d2*dot(oh,oh));
                    });
                }
                if(!donor(o,1) && !donor(j,-1)) continue;
                const [x,y]=point(a),[u,v]=point(b);
                ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.stroke();
            }
        }
        ctx.setLineDash([]);
        seedIds.forEach((o,i)=>{
            const [x,y]=point(xyz(o));
            ctx.beginPath();ctx.arc(x,y,i?19:22,0,2*Math.PI);
            ctx.lineWidth=5;ctx.strokeStyle='white';ctx.stroke();
            ctx.lineWidth=3;ctx.strokeStyle=i?'#009ea4':'#163be1';ctx.stroke();
        });
        ctx.restore();
    }

    let renderGL;
    document.getElementById('target-k').addEventListener('input',draw);
    repeat.addEventListener('click',()=>{md.reseed();draw();});
    function setupRenderer() {
        try {
            renderGL=createRenderer(surface,md,positions);
        } catch(error) {
            console.warn('WebGL unavailable, using Canvas',error);
            renderGL=null;
        }
        surface.hidden=!renderGL;
    }
    setupRenderer();
    surface.addEventListener('webglcontextlost',event=>{
        event.preventDefault();
        renderGL=null;
        surface.hidden=true;
        draw();
    });
    surface.addEventListener('webglcontextrestored',()=>{setupRenderer();draw();});

    // Orthographic projection, with a gentle change of viewpoint.
    function draw() {
        const angle = Math.PI/4 + .13*Math.sin(time/960);
        const c = Math.cos(angle), s = Math.sin(angle);
        ctx.clearRect(0,0,460,450);
        const project=cellProjection(c,s);
        drawCellEdges(ctx,project,false);
        if(renderGL) renderGL(c,s);
        else drawFallback(project);
        drawCellEdges(ctx,project,true);
        drawSeed(project);
    }

    function drawFallback(project) {
        const atoms = Array.from({length: md.count()}, (_,i) =>
            project(positions[3*i]-.5,positions[3*i+1]-.5,positions[3*i+2]-.5));
        const objects = [];
        atoms.forEach(([x,y,z],i)=>{
            const hydrogen = i%3!==0;
            if (hydrogen) {
                const [a,b,d]=atoms[i-i%3];
                objects.push({z:Math.min(d,z)-.001,draw(){
                    ctx.beginPath(); ctx.moveTo(a,b); ctx.lineTo(x,y);
                    ctx.lineWidth=5; ctx.strokeStyle='#8894a8'; ctx.stroke();
                }});
            }
            objects.push({z,draw(){
                const r=hydrogen?9.5:16;
                const ball=ctx.createRadialGradient(x-r*.38,y-r*.45,0,x,y,r);
                ball.addColorStop(0,'white');
                ball.addColorStop(.38,hydrogen?'#fff':'#ff5247');
                ball.addColorStop(.82,hydrogen?'#e9eff6':'#db151c');
                ball.addColorStop(1,hydrogen?'#c1cada':'#8a0411');
                ctx.fillStyle=ball;
                ctx.beginPath(); ctx.arc(x,y,r,0,Math.PI*2); ctx.fill();
                ctx.strokeStyle=hydrogen?'#8493a8':'#9d1524';
                ctx.lineWidth=.8; ctx.stroke();
            }});
        });
        objects.sort((a,b)=>a.z-b.z).forEach(o=>o.draw());
    }

    const fps = 30;
    const frameInterval = 1000 / fps;
    let nextDraw;
    const stepsPerFrame = 4; // AA advances 4 fs, CG advances 4–12 fs
    const visible = new Set();
    let frame;
    function animate(now) {
        frame = requestAnimationFrame(animate);
        if (now + 0.5 < nextDraw) return;
        // Keep the deadline independent of display refresh and timer jitter.
        do { nextDraw += frameInterval; } while (nextDraw <= now + 0.5);
        temperatureSum += md.advance(stepsPerFrame); // 1 fs per AA step
        md.cg_step(stepsPerFrame);
        time += stepsPerFrame;
        samples += stepsPerFrame;
        const mean = (temperatureSum / samples).toFixed(1);
        if (reading.textContent !== mean) reading.textContent = mean;
        updateZoom(time);
        if(visible.has(canvas)) draw();
        if(visible.has(bulk)) drawBulk(time);
    }
    function refresh() {
        cancelAnimationFrame(frame);
        nextDraw = performance.now() + frameInterval;
        if (visible.size && !paused && !document.hidden)
            frame = requestAnimationFrame(animate);
    }
    const sizes = new ResizeObserver(()=>{
        resize();
        draw();
        drawBulk(time,true);
    });
    sizes.observe(canvas);
    sizes.observe(bulk);
    const observer = new IntersectionObserver(entries => {
        for(const entry of entries) {
            if(entry.isIntersecting) visible.add(entry.target);
            else visible.delete(entry.target);
        }
        refresh();
    });
    observer.observe(canvas);
    observer.observe(bulk);
    document.addEventListener('playback',refresh);
    document.addEventListener('visibilitychange',refresh);
}

// Direct links to research and education need no simulation downloads or warm-up.
const simulationLoader = new IntersectionObserver((entries, observer) => {
    if (!entries.some(entry => entry.isIntersecting)) return;
    observer.disconnect();
    const modules = ['model', 'renderer', 'pod-data', 'pipe', 'wall', 'scales'];
    Promise.all(modules.map(name => new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.async = false;
        script.src = 'simulation/' + name + '.js';
        script.onload = resolve;
        script.onerror = reject;
        document.head.append(script);
    }))).then(start).catch(error => {
        console.error(error);
        toggle.disabled = true;
        toggle.textContent = 'Simulation unavailable';
    });
});
simulationLoader.observe(document.querySelector('.scales'));
