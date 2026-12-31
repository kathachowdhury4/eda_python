"""Actual offscreen OpenGL ES shader test using Mesa EGL.
Runs the exact shaders embedded in the WebGL renderer. Reports software vs hardware.
A successful software driver is not dedicated GPU hardware qualification.
"""
import ctypes as C
import ctypes.util
import json, re
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
P=C.c_void_p;I=C.c_int;U=C.c_uint;F=C.c_float;S=C.c_char_p
egl=C.CDLL(ctypes.util.find_library("EGL") or "libEGL.so.1")
gl=C.CDLL(ctypes.util.find_library("GLESv2") or "libGLESv2.so.2")
def fn(lib,name,rest,*args):
    f=getattr(lib,name);f.restype=rest;f.argtypes=list(args);return f
platform=fn(egl,"eglGetPlatformDisplay",P,U,P,P);d=platform(0x31DD,None,None)
major=I();minor=I();initialize=fn(egl,"eglInitialize",U,P,C.POINTER(I),C.POINTER(I))
if not d or not initialize(d,C.byref(major),C.byref(minor)):raise RuntimeError("No surfaceless EGL")
fn(egl,"eglBindAPI",U,U)(0x30A0)
attrs=(I*15)(0x3033,1,0x3040,4,0x3024,8,0x3023,8,0x3022,8,0x3021,8,0x3025,24,0x3038)
cfg=P();num=I();assert fn(egl,"eglChooseConfig",U,P,C.POINTER(I),C.POINTER(P),I,C.POINTER(I))(d,attrs,C.byref(cfg),1,C.byref(num)) and num.value
surface=fn(egl,"eglCreatePbufferSurface",P,P,P,C.POINTER(I))(d,cfg,(I*5)(0x3057,128,0x3056,128,0x3038))
context=fn(egl,"eglCreateContext",P,P,P,P,C.POINTER(I))(d,cfg,None,(I*3)(0x3098,2,0x3038))
assert context and surface and fn(egl,"eglMakeCurrent",U,P,P,P,P)(d,surface,surface,context)
getstr=fn(gl,"glGetString",S,U);renderer=getstr(0x1F01).decode();vendor=getstr(0x1F00).decode();version=getstr(0x1F02).decode()
src=(ROOT/"eda"/"webgl_renderer.js").read_text()
vs=re.search(r'gl.VERTEX_SHADER, `(.*?)`',src,re.S).group(1)
fs=re.search(r'gl.FRAGMENT_SHADER, `(.*?)`',src,re.S).group(1)
def compile_shader(kind,source):
    sh=fn(gl,"glCreateShader",U,U)(kind);buf=S(source.encode())
    fn(gl,"glShaderSource",None,U,I,C.POINTER(S),P)(sh,1,C.byref(buf),None);fn(gl,"glCompileShader",None,U)(sh)
    ok=I();fn(gl,"glGetShaderiv",None,U,U,C.POINTER(I))(sh,0x8B81,C.byref(ok))
    if not ok.value:
        log=C.create_string_buffer(4096);fn(gl,"glGetShaderInfoLog",None,U,I,P,P)(sh,4096,None,log);raise RuntimeError(log.value.decode())
    return sh
pr=fn(gl,"glCreateProgram",U)()
for sh in (compile_shader(0x8B31,vs),compile_shader(0x8B30,fs)):fn(gl,"glAttachShader",None,U,U)(pr,sh)
fn(gl,"glLinkProgram",None,U)(pr);ok=I();fn(gl,"glGetProgramiv",None,U,U,C.POINTER(I))(pr,0x8B82,C.byref(ok));assert ok.value
fn(gl,"glUseProgram",None,U)(pr)
uloc=fn(gl,"glGetUniformLocation",I,U,S);u2=fn(gl,"glUniform2f",None,I,F,F);u1=fn(gl,"glUniform1f",None,I,F)
# Projection with az=0, el=0, use x/z as screen plane; physical y is depth.
for n,val in {"uAzimuth":(1,0),"uElevation":(1,0),"uScale":(1,1),"uPan":(0,0)}.items():u2(uloc(pr,n.encode()),*val)
for n,val in {"uZScale":1,"uAlpha":1,"uDepth":.38}.items():u1(uloc(pr,n.encode()),val)
buf=U();fn(gl,"glGenBuffers",None,I,C.POINTER(U))(1,C.byref(buf));fn(gl,"glBindBuffer",None,U,U)(0x8892,buf)
# Interpolated red/green/blue front triangle; solid yellow farther triangle.
coords=np.array([[-.8,.5,-.8,1,0,0],[.8,.5,-.8,0,1,0],[0,.5,.8,0,0,1],
                 [-.8,-.5,-.8,1,1,0],[.8,-.5,-.8,1,1,0],[0,-.5,.8,1,1,0]],dtype=np.float32)
fn(gl,"glBufferData",None,U,C.c_ssize_t,P,U)(0x8892,coords.nbytes,P(coords.ctypes.data),0x88E4)
for name,offset in [(b"aPosition",0),(b"aColor",12)]:
    a=fn(gl,"glGetAttribLocation",I,U,S)(pr,name);assert a>=0
    fn(gl,"glEnableVertexAttribArray",None,U)(a);fn(gl,"glVertexAttribPointer",None,U,I,U,U,I,P)(a,3,0x1406,0,24,P(offset))
fn(gl,"glViewport",None,I,I,I,I)(0,0,128,128)
fn(gl,"glClearColor",None,F,F,F,F)(0,0,0,0);fn(gl,"glClear",None,U)(0x4000|0x0100)
fn(gl,"glEnable",None,U)(0x0B71);fn(gl,"glDepthFunc",None,U)(0x0203);fn(gl,"glDrawArrays",None,U,I,I)(4,0,6)
pix=np.zeros((128,128,4),dtype=np.uint8);fn(gl,"glReadPixels",None,I,I,I,I,U,U,P)(0,0,128,128,0x1908,0x1401,P(pix.ctypes.data))
assert fn(gl,"glGetError",U)()==0
center=pix[64,64].tolist();assert min(center[:3])>10 and max(center[:3])<220 and center[3]==255,center
assert (pix[0,0]==0).all()
software=any(s in renderer.lower() for s in ("llvmpipe","softpipe","swiftshader","software"))
report={"renderer":renderer,"vendor":vendor,"driver":version,"egl_version":f"{major.value}.{minor.value}","center_rgba":center,
        "shader_compilation_passed":True,"depth_test_passed":True,"color_interpolation_passed":True,"hardware_gpu_verified":False,
        "software_renderer_detected":software,"scope":"Actual EGL OpenGL ES offscreen execution of the same shader source. Not browser WebGL driver certification."}
(ROOT/"reports"/"webgl_shader_evidence008.json").write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
