function createRenderer(surface, md, positions) {
    const gl = surface.getContext('webgl2', {
        powerPreference: 'low-power', failIfMajorPerformanceCaveat: true,
        antialias: true, depth: false
    });
    if (!gl) return null;
    const n = md.count();
    const projection = `
        uniform vec2 angle;
        vec3 project(vec3 xyz) {
            vec3 p = xyz - .5;
            float depth = dot(p.xz, angle.yx);
            return vec3(230. + 231.*dot(p.xz,angle*vec2(1.,-1.)),
                        179. + 231.*(.38*depth-.925*p.y), .925*depth+.38*p.y);
        }
        vec4 clip(vec2 p) { return vec4(p/vec2(230.,-225.)+vec2(-1.,1.),0.,1.); }
    `;
    function program(vertex, fragment) {
        const p = gl.createProgram();
        for (const [type,src] of [[gl.VERTEX_SHADER,vertex],[gl.FRAGMENT_SHADER,fragment]]) {
            const shader = gl.createShader(type);
            gl.shaderSource(shader,'#version 300 es\nprecision highp float;\n'+src);
            gl.compileShader(shader);
            if (!gl.getShaderParameter(shader,gl.COMPILE_STATUS))
                throw new Error(gl.getShaderInfoLog(shader));
            gl.attachShader(p,shader);
            gl.deleteShader(shader);
        }
        gl.linkProgram(p);
        if (!gl.getProgramParameter(p,gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
        return p;
    }
    const molecule = program(projection+`
        uniform vec3 atoms[${n}];
        uniform float resolution;
        uniform int bonds;
        flat out int kind;
        void main(){
            int id=gl_VertexID;
            if(bonds==1){
                int h=(id/12)*3+1+(id/6)%2;
                vec2 a=project(atoms[(h/3)*3]).xy, b=project(atoms[h]).xy;
                vec2 axis=b-a;
                vec2 perp=vec2(-axis.y,axis.x)*2.5/max(length(axis),.01);
                int j=id%6;
                gl_Position=clip(((j==1||j==2||j==4)?b:a)+((j==2||j==4||j==5)?perp:-perp));
                kind=2;
            } else {
                kind=id%3==0?0:1;
                gl_Position=clip(project(atoms[id]).xy);
                gl_PointSize=(kind==0?32.:19.)*resolution;
            }
        }`,`
        flat in int kind;
        out vec4 pixel;
        void main(){
            if(kind==2){pixel=vec4(.53,.58,.66,1.);return;}
            vec2 p=gl_PointCoord*2.-1.;
            float r=length(p);
            if(r>1.) discard;
            vec3 normal=vec3(p,sqrt(max(0.,1.-r*r)));
            float light=max(0.,dot(normal,normalize(vec3(-.4,-.6,.8))));
            vec3 base=kind==0?vec3(1.,.075,.075):vec3(.99,1.,1.);
            vec3 shade=base*mix(kind==0?.51:.8,1.,light);
            shade+=.85*pow(max(0.,dot(normal,normalize(vec3(-.32,-.4,.86)))),25.);
            pixel=vec4(shade,1.-smoothstep(.90,1.,r));
        }`);
    const loc=(p,name)=>gl.getUniformLocation(p,name);
    const atomAngle=loc(molecule,'angle'), atomData=loc(molecule,'atoms[0]');
    const bonds=loc(molecule,'bonds'), resolution=loc(molecule,'resolution');
    const coords=new Float32Array(positions.length);
    function buffer(target,data,usage=gl.STATIC_DRAW){
        const b=gl.createBuffer();
        gl.bindBuffer(target,b);
        gl.bufferData(target,data,usage);
        return b;
    }
    const order=new Uint16Array(n), depths=new Float32Array(n);
    for(let i=0;i<n;i++) order[i]=i;
    gl.bindVertexArray(null);
    const sorted=buffer(gl.ELEMENT_ARRAY_BUFFER,order,gl.DYNAMIC_DRAW);
    gl.enable(gl.BLEND);
    gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    const compare=(a,b)=>depths[a]-depths[b];
    return (c,s)=>{
        gl.viewport(0,0,surface.width,surface.height);
        gl.clear(gl.COLOR_BUFFER_BIT);
        gl.useProgram(molecule);
        coords.set(positions);
        for(let i=0;i<n;i++) depths[i]=.925*(s*coords[3*i]+c*coords[3*i+2])+.38*coords[3*i+1];
        order.sort(compare);
        gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,sorted);
        gl.bufferSubData(gl.ELEMENT_ARRAY_BUFFER,0,order);
        gl.uniform3fv(atomData,coords);
        gl.uniform2f(atomAngle,c,s);
        gl.uniform1f(resolution,surface.width/460);
        gl.uniform1i(bonds,1);
        gl.drawArrays(gl.TRIANGLES,0,n*4);
        gl.uniform1i(bonds,0);
        gl.drawElements(gl.POINTS,n,gl.UNSIGNED_SHORT,0);
    };
}
