/* Offline WebGL scientific surface rasterizer with graceful canvas fallback.
   Original code; the simulation fields remain Python computed.
   All positions normalized before float32 upload to preserve small SI geometry.
*/
class EDAWebGLRenderer {
  constructor(canvas) {
    this.canvas = canvas; this.ready = false; this.gl = null; this.description = "Canvas 2D (WebGL unavailable)";
    if (!canvas || typeof canvas.getContext !== "function") return;
    try {
      const gl = canvas.getContext("webgl", {alpha:true, antialias:true, depth:true, preserveDrawingBuffer:true, premultipliedAlpha:false});
      if (!gl || typeof gl.createShader !== "function") return;
      this.gl = gl;
      const shader = (kind, source) => {
        const sh = gl.createShader(kind); gl.shaderSource(sh, source); gl.compileShader(sh);
        if(!gl.getShaderParameter(sh,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh));
        return sh;
      };
      const vs = shader(gl.VERTEX_SHADER, `
        attribute vec3 aPosition; attribute vec3 aColor;
        uniform vec2 uAzimuth, uElevation, uScale, uPan;
        uniform float uZScale, uAlpha, uDepth;
        varying vec4 vColor;
        void main(){
          vec3 p=aPosition; p.z*=uZScale;
          float x=uAzimuth.x*p.x-uAzimuth.y*p.y;
          float y=uAzimuth.y*p.x+uAzimuth.x*p.y;
          float z=uElevation.x*y+uElevation.y*p.z;
          float sy=uElevation.x*p.z-uElevation.y*y;
          gl_Position=vec4(uPan.x+x*uScale.x,uPan.y+sy*uScale.y,-z*uDepth,1.0);
          vColor=vec4(aColor,uAlpha);
        }`);
      const fs = shader(gl.FRAGMENT_SHADER, `
        precision mediump float; varying vec4 vColor;
        void main(){gl_FragColor=vColor;}`);
      const program=gl.createProgram(); gl.attachShader(program,vs);gl.attachShader(program,fs);gl.linkProgram(program);
      if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(program));
      gl.deleteShader(vs);gl.deleteShader(fs);this.program=program;this.buffer=gl.createBuffer();
      this.a={pos:gl.getAttribLocation(program,"aPosition"),color:gl.getAttribLocation(program,"aColor")};
      this.u={};for(const n of ["uAzimuth","uElevation","uScale","uPan","uZScale","uAlpha","uDepth"])this.u[n]=gl.getUniformLocation(program,n);
      const ext=gl.getExtension("WEBGL_debug_renderer_info");
      this.description=(ext?gl.getParameter(ext.UNMASKED_RENDERER_WEBGL):gl.getParameter(gl.RENDERER))||"WebGL renderer (hardware unspecified)";
      this.ready=true;this.calls=0;this.vertexCount=0;
      canvas.addEventListener("webglcontextlost", e=>{e.preventDefault();this.ready=false;this.description="Canvas 2D (WebGL context lost)";if(this.onLost)this.onLost();});
    } catch(err){this.description="Canvas 2D (WebGL initialization failed)";this.ready=false;}
  }
  static rgb(css) {
    const a=String(css).match(/\d+(?:\.\d+)?/g);
    return a&&a.length>=3?a.slice(0,3).map(x=>Math.max(0,Math.min(255,Number(x)))/255):[.6,.7,.8];
  }
  render(polys,camera,colorAt,wire=false){
    if(!this.ready)return false;
    const {gl,canvas}=this;const {W,H,ratio,extent,center,az,el,span,pan,zscale,opacity}=camera;
    if(!Number.isFinite(extent)||extent<=0||polys.length>300000)return false;
    try{
      const cw=Math.round(W*ratio),ch=Math.round(H*ratio);
      if(canvas.width!==cw||canvas.height!==ch){canvas.width=cw;canvas.height=ch}
      gl.viewport(0,0,cw,ch);gl.clearColor(0,0,0,0);gl.clearDepth(1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.useProgram(this.program);gl.bindBuffer(gl.ARRAY_BUFFER,this.buffer);
      const data=new Float32Array(polys.length*18);let k=0;
      // CPU supplies the section/isosurface triangulation; shaders project, interpolate colors and rasterize with depth.
      for(const p of polys)for(let i=0;i<3;i++){
        const v=p.pts[i],rgb=EDAWebGLRenderer.rgb(p.color||colorAt(p.vals[i]));
        for(let j=0;j<3;j++)data[k++]=(v[j]-center[j])/extent;
        for(let j=0;j<3;j++)data[k++]=rgb[j];
      }
      gl.bufferData(gl.ARRAY_BUFFER,data,gl.DYNAMIC_DRAW);
      gl.enableVertexAttribArray(this.a.pos);gl.enableVertexAttribArray(this.a.color);
      gl.vertexAttribPointer(this.a.pos,3,gl.FLOAT,false,24,0);gl.vertexAttribPointer(this.a.color,3,gl.FLOAT,false,24,12);
      gl.uniform2f(this.u.uAzimuth,Math.cos(az),Math.sin(az));gl.uniform2f(this.u.uElevation,Math.cos(el),Math.sin(el));
      gl.uniform2f(this.u.uScale,2*span*extent/W,2*span*extent/H);
      gl.uniform2f(this.u.uPan,2*(W*.48+pan[0])/W-1,1-2*(H*.51+pan[1])/H);
      gl.uniform1f(this.u.uZScale,zscale);gl.uniform1f(this.u.uAlpha,opacity);gl.uniform1f(this.u.uDepth,.38/Math.max(1,zscale));
      gl.enable(gl.BLEND);gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
      if(opacity<.999){gl.disable(gl.DEPTH_TEST);gl.depthMask(false)}else{gl.enable(gl.DEPTH_TEST);gl.depthFunc(gl.LEQUAL);gl.depthMask(true)}
      gl.drawArrays(gl.TRIANGLES,0,polys.length*3);gl.depthMask(true);gl.flush();
      if(gl.getError()!==gl.NO_ERROR)throw new Error("WebGL draw error");
      this.calls++;this.vertexCount=polys.length*3;return true;
    }catch(err){this.ready=false;this.description="Canvas 2D (WebGL draw failed)";return false}
  }
}
