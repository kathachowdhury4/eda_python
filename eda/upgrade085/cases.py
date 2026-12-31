"""Independent analytic acceptance fixtures. No calls to production kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from statistics import NormalDist
from .project import OPS

def pairs(a: '_EDAAny') -> 'list[_EDAAny]':
    return [[[float(complex(x).real),float(complex(x).imag)] for x in r] for r in a]

def cases() -> 'list[_EDAAny]':
    out={name:[] for name in OPS}
    def add(op: '_EDAAny',label: '_EDAAny',expected: '_EDAAny',**params: '_EDAAny') -> None:
        out[op].append(dict(operation=op,requirement=label,expected=expected,parameters=params))
    for i in range(10):
        a=i+1; z=50.; s=(i-4)/10; R=10.+5*i; I2=[[1,0],[0,1]]
        _rf_cases(add, i, a, z, s, R)
        _digital_cases(add, i, a)
        _interconnect_cases(add, i, a, s)
        _mesh_cases(add, a)
        _semiconductor_cases(add, i, a)
        _vehicle_cases(add, i, a)
        _control_cases(add, a)
        _thermal_cases(add, a)
    assert all(len(v)==10 for v in out.values())
    return [dict(id=f'N085-{j:03d}-{k:02d}',**c) for j,(op,cs) in enumerate(out.items(),1) for k,c in enumerate(cs,1)]


def _rf_cases(add: '_EDAAny', i: '_EDAAny', a: '_EDAAny', z: '_EDAAny', s: '_EDAAny', R: '_EDAAny') -> None:
    add('s_to_z','Diagonal real reflection to impedance',pairs([[z*(1+s)/(1-s),0],[0,z*(1+s)/(1-s)]]),s=pairs([[s,0],[0,s]]),z0=z)
    add('z_to_s','Matched or mismatched real load',pairs([[(R-z)/(R+z),0],[0,(R-z)/(R+z)]]),z=pairs([[R,0],[0,R]]),z0=z)
    add('renormalize','Physical load unchanged by reference impedance',pairs([[(R-75)/(R+75)]]),s=pairs([[(R-z)/(R+z)]]),z_old=z,z_new=75)
    add('chain_cascade','Series impedance matrices add',pairs([[1,3*a],[0,1]]),blocks=[pairs([[1,a],[0,1]]),pairs([[1,2*a],[0,1]])])
    add('deembed','Remove two known series fixtures',pairs([[1,a],[0,1]]),measured=pairs([[1,6*a],[0,1]]),left=pairs([[1,2*a],[0,1]]),right=pairs([[1,3*a],[0,1]]))
    add('mixed_mode','Equal independent ports preserve modal eigenvalue',pairs(np.eye(4)*s),s=pairs(np.eye(4)*s))
    add('passivity','Largest singular value of diagonal complex reflection',a/10,s=pairs([[1j*a/10,0],[0,.03]]))
    g=a/20; h=.2
    add('rollett','Matched bilateral gain stability factor',[(1+(g*h)**2)/(2*g*h),g*h],s=pairs([[0,h],[g,0]]))
    f=[1e8,2e8,3e8,4e8];delay=a*1e-10
    add('group_delay','Linear phase yields constant propagation delay',[delay]*4,frequency_hz=f,phase_rad=[-2*math.pi*x*delay for x in f])
    add('tdr','Positive and negative impedance reflection',[(R-z)/(R+z),0],impedances_ohm=[R,z],z0=z)


def _digital_cases(add: '_EDAAny', i: '_EDAAny', a: '_EDAAny') -> None:
    # Explicit Gray and extended Hamming code lookup (even parity).
    gray=[0,1,3,2,6,7,5,4,12,13,15,14,10,11,9,8]
    ham=[0x00,0x87,0x99,0x1e,0xaa,0x2d,0x33,0xb4,0x4b,0xcc,0xd2,0x55,0xe1,0x66,0x78,0xff]
    add('gray_encode','Reflected binary Gray code truth table',gray[i],value=i,width=4)
    add('gray_decode','Inverse Gray code truth table',i,value=gray[i],width=4)
    add('secded_encode','Extended Hamming (8,4) reference codeword',ham[i],data=i)
    corrupt=ham[i]^(1<<(i%8)) if i<8 else (ham[i]^3 if i==8 else ham[i])
    add('secded_decode','Single-bit recovery, double-bit detection or clean word',([i,1] if i<8 else [-1,2] if i==8 else [i,0]),word=corrupt)
    # Polynomial long division independent from shift-register byte processing.
    msg=bytes([i,0x31,0xa7]);polynomial=int.from_bytes(msg,'big')<<8
    while polynomial.bit_length()>8:polynomial^=0x107<<(polynomial.bit_length()-9)
    add('crc8','CRC-8 polynomial long-division residue',polynomial,data=list(msg))
    add('min_cut_capacity','Two disjoint routes with known bottlenecks',3*a,nodes=4,edges=[[0,1,a],[1,3,2*a],[0,2,3*a],[2,3,2*a]],source=0,sink=3)
    add('clock_uncertainty','Multicycle setup with unchanged same-cycle hold',[a*10-8,1.],period_s=10,cycles=a,setup_s=2,hold_s=1,launch_early_s=1,launch_late_s=2,capture_early_s=1,capture_late_s=2,data_early_s=4,data_late_s=4,jitter_s=1)
    add('fifo_depth','Burst occupancy before service and final backlog',[2*a,a],arrivals=[a,a,0],service=[0,a,0])
    add('synchronizer_mtbf','Technology-parameter log mean time to failure',a-math.log(1e5),clock_hz=1e8,data_hz=1e6,tau_s=1e-9,resolution_s=a*1e-9,t0_s=1e-9)
    add('assign_scan_chains','Greedy balancing for identical segment lengths',[2*a,2*a],lengths=[a]*4,chains=2)


def _interconnect_cases(add: '_EDAAny', i: '_EDAAny', a: '_EDAAny', s: '_EDAAny') -> None:
    add('dc_grid','Series supply ladder with known current drops',[5,5-.01*a,5-.02*a],nodes=3,edges=[[0,1,.1],[1,2,.1]],loads_A=[0,0,.1*a],voltage_V=5)
    add('ladder_elmore','Two-stage first and second moment delay',[3*a,7*a],resistance=[a,2*a],capacitance=[1,2])
    add('coupled_cap_delay','Miller coupling effective RC half-rise',math.log(2)*a*(2+3*(1-s)),r_ohm=a,ground_F=2,coupling_F=3,switch_ratio=s)
    add('decap_droop','Charge conservation plus ESR',a*.03,current_A=a,cap_F=.001,time_s=.00001,esr_ohm=.02)
    add('black_lifetime_ratio','Equal temperature isolates current-density exponent',2*math.log(a),j1=a,j2=1,temp1_K=300,temp2_K=300,activation_eV=.7,exponent=2)
    add('transmission_step','Matched source/load voltage divider',[0,a/2],z0=50,load_ohm=50,source_ohm=50,source_V=a)
    add('differential_skew','Velocity-factor length difference',2*a/299792458,length1_m=a,length2_m=0,epsilon_eff=4)
    add('via_parallel','Equal parallel resistors split signed current',[a/2,1.,1.],resistance_ohm=[a,a],current_A=2)
    w=2*math.pi*a
    add('pdn_impedance','Parallel resistor-capacitor closed form',[1/(1+w*w),-w/(1+w*w)],frequency_Hz=a,R_ohm=1,L_H=0,C_F=1)
    add('eye_jitter','Gaussian quantile eye-opening budget',1e-9-a*1e-12-2e-12*NormalDist().inv_cdf(1-1e-5/2),ui_s=1e-9,deterministic_s=a*1e-12,rms_random_s=1e-12,ber=1e-5)


def _mesh_cases(add: '_EDAAny', a: '_EDAAny') -> None:
    v=[[0,0,0],[a,0,0],[0,a,0],[0,0,a]];vol=a**3/6
    add('tetra_quality','Scale-invariant right tetra aspect metric',[vol,12*(.5)**(2/3)/9],vertices=v)
    add('barycentric','Interior centroid affine reconstruction',[.25]*4,vertices=v,point=[a/4]*3)
    add('affine_gradient','Manufactured exact linear scalar field',[2,-3,4],vertices=v,values=[1,1+2*a,1-3*a,1+4*a])
    add('tetra_flux','Divergence theorem for F=(x,y,z)',[3*vol,vol],vertices=v,vector_field=v)
    rot=[[0,-1,0],[1,0,0],[0,0,1]];stress=[[a,0,0],[0,2*a,0],[0,0,3*a]];rotated=[[2*a,0,0],[0,a,0],[0,0,3*a]]
    add('stress_transform','Ninety-degree tensor rotation',rotated,stress=stress,rotation=rot)
    add('periodic_cell_tensor','Anisotropy principal axes rotate with cell',rotated,tensor=stress,rotation=rot)
    add('von_mises','Uniaxial equivalent stress',a,stress=[[a,0,0],[0,0,0],[0,0,0]])
    add('principal_stresses','Principal values of diagonal stress tensor',[a,2*a,3*a],stress=stress)
    add('mesh_boundary','Right-tetra surface area and volume',[vol,a*a*(3+math.sqrt(3))/2,4],nodes=v,tets=[[0,1,2,3]])
    add('plane_section','Parallel triangular cross-section',a*a/8,vertices=v,tets=[[0,1,2,3]],normal=[0,0,1],offset=a/2)


def _semiconductor_cases(add: '_EDAAny', i: '_EDAAny', a: '_EDAAny') -> None:
    k=1.380649e-23;q=1.602176634e-19;eps=11.7*8.8541878128e-12;N=a*1e21;T=300.
    W=math.sqrt(4*eps/(q*N))
    add('depletion_junction','Symmetric abrupt Si junction',[W,W/2,W/2,eps/W],na=N,nd=N,epsilon_r=11.7,potential_V=1)
    add('debye_length','Electrostatic screening length',math.sqrt(eps*k*T/(q*q*N)),density_m3=N,temperature_K=T,epsilon_r=11.7)
    D=.01*a*k*T/q
    add('semiconductor_diffusion','Einstein relation and diffusion length',[D,math.sqrt(D*1e-6)],mobility_m2_Vs=.01*a,temperature_K=T,lifetime_s=1e-6)
    add('mos_body_effect','Body bias chosen for exact root',.5+.1*i,vth0_V=.5,gamma=.1,phi_V=1,vsb_V=(1+i)**2-1)
    add('subthreshold_swing','Thermal voltage decade slope',math.log(10)*k*(T+a)/q,temperature_K=T+a,ideality=1)
    n=1+a*.1; refl=((n-1)/(n+1))**2
    add('fresnel_air','Normal incidence polarization equality',[refl,refl],n1=1,n2=n,incidence_rad=0)
    add('bragg_reflectance','Quarter-wave index-stack reflectance',((1-(1.5)**(2*a))/(1+(1.5)**(2*a)))**2,nh=1.5,nl=1,n_env=1,pairs=a)
    add('ring_transfer','On-resonance critically coupled ring extinction',0.,roundtrip_amplitude=a/11,self_coupling=a/11,phase_rad=0)
    photo=.001*a
    add('photodiode_noise','Shot and Johnson noise in quadrature',[photo,math.sqrt(2*q*photo*1e6+4*k*T*1e6/50)],power_W=photo,responsivity_A_W=1,dark_A=0,bandwidth_Hz=1e6,load_ohm=50,temperature_K=T)
    add('thermal_rc_foster','One time constant gives 63.2 percent rise',a*2*(1-math.exp(-1)),power_W=a,resistances_K_W=[2],time_constants_s=[3],time_s=3)


def _vehicle_cases(add: '_EDAAny', i: '_EDAAny', a: '_EDAAny') -> None:
    p=i%9; ext=11 if i<9 else 29;bits=47+8*p+(20 if ext==29 else 0)+(33+8*p+(20 if ext==29 else 0))//4
    add('can_bit_budget','Classical CAN conservative serialized-frame bit budget',[bits,bits/500000],payload_bytes=p,identifier_bits=ext,bitrate=500000)
    add('can_response','Single highest-priority frame without contention',[a*.001,True],periods_s=[.1],frame_s=[a*.001],priorities=[0],target=0,jitter_s=[0])
    vals=[i,255];summ=(i if i else 255)
    add('lin_checksum','End-around carry checksum',255-summ,data=vals)
    add('battery_coulomb','Constant discharge with known amp-hours',[.9-a*.05,0],soc=.9,capacity_Ah=20,current_A=a,duration_s=3600)
    pol=a*.1*(1-math.exp(-1))
    add('battery_thevenin','One-RC step at its time constant',[4-a*.01-pol,pol],ocv_V=4,current_A=a,r0_ohm=.01,r1_ohm=.1,c1_F=10,initial_polarization_V=0,time_s=1)
    add('thermal_derating','Linear current derating interpolation',100-10*a,temperature_K=300+a,limit_K=300,cutoff_K=310,rated_A=100)
    add('brake_distance','Constant deceleration and reaction kinematics',a+a*a/10,speed_m_s=a,decel_m_s2=5,reaction_s=1)
    add('bicycle_yaw','Zero/finite steering kinematic yaw',a*.2/2,speed_m_s=a,wheelbase_m=2,steering_rad=math.atan(.2))
    add('motor_efficiency','Electrical-to-mechanical power balance',[a/20,200-10*a],voltage_V=20,current_A=10,torque_Nm=a,speed_rad_s=10)
    add('watchdog_schedule','Timeout deadline margin and feasibility',[9-a,float(a<=9)],period_s=a,jitter_s=.5,execution_s=.5,timeout_s=10)


def _control_cases(add: '_EDAAny', a: '_EDAAny') -> None:
    add('zoh','Scalar stable state transition and held input',[[[math.exp(-a)]],[[1-math.exp(-a)]]],A=[[-1]],B=[[1]],dt_s=a)
    add('controllability','Independent diagonal dynamics with shared excitation',2,A=[[-1,0],[0,-a-1]],B=[[1],[1]])
    add('observability','Independent diagonal dynamics measured jointly',2,A=[[-1,0],[0,-a-1]],C=[[1,1]])
    add('lyapunov','Scalar continuous Lyapunov exact solution',[[1/a]],A=[[-a]],Q=[[2]])
    # A=1, B=1, Q=q, R=1 => P=(q+sqrt(q²+4q))/2.
    P=(a+math.sqrt(a*a+4*a))/2
    add('lqr','Scalar DARE stabilizing solution',[[P/(1+P)]],A=[[1]],B=[[1]],Q=[[a]],R=[[1]])
    add('kalman_scalar','Equal prior and measurement precision',[a/2,1,.5],x=0,P=2,measurement=a,R=2)
    add('pid_antiwindup','Pure proportional clipping with zero integral gain',[min(a,4),-min(a,4),0.],kp=1,ki=0,kd=0,dt=.1,errors=[a,-a,0],limit=4)
    add('lead_lag_response','Pole-zero cancellation yields constant real gain',[a,0],frequency_Hz=a,zero_rad_s=10,pole_rad_s=10,gain=a)
    add('fir_response','Two-tap FIR at half Nyquist',[a,-a],coefficients=[a,a],normalized_frequency=.25)
    lsb=2/2**a
    add('quantization_snr','Ideal full-scale sine quantization noise',[lsb,lsb/math.sqrt(12),10*math.log10(1.5*4**a)],bits=a,full_scale_V=2)


def _thermal_cases(add: '_EDAAny', a: '_EDAAny') -> None:
    add('thermal_network','Series conduction under fixed thermal power',[300,300+2*a,300+5*a],nodes=3,edges=[[0,1,2],[1,2,3]],power_W=[0,0,a],boundary_K=300)
    end=300+a
    add('radiation_equilibrium','Manufactured radiation plus convection equilibrium',end,power_W=.8*5.670374419e-8*(end**4-300**4)+2*(end-300),area_m2=1,emissivity=.8,ambient_K=300,convection_W_m2K=2)
    add('parallel_thermal_resistance','Identical thermal paths in parallel',a/3,resistances_K_W=[a]*3)
    add('thermal_mismatch','Differential thermal expansion',1e-6*a,alpha1_K=2e-6,alpha2_K=1e-6,delta_K=a,length_m=1)
    add('beam_buckling','Pinned-pinned Euler load',math.pi**2*a,E_Pa=a,I_m4=4,length_m=2,effective_factor=1)
    add('modal_frequencies','Uncoupled mass-spring exact frequencies',[a/(2*math.pi),2*a/(2*math.pi)],stiffness=[[a*a,0],[0,8*a*a]],mass=[[1,0],[0,2]])
    add('fatigue_damage','Two stress blocks linear Miner accumulation',a*.15,cycles=[a,2*a],cycles_to_failure=[20,20])
    add('weibull_failure','Exponential special case of Weibull',1-math.exp(-a/10),time_s=a,eta_s=10,beta=1)
    add('arrhenius_acceleration','Equal use and stress temperature invariance',1.,activation_eV=a*.1,use_K=300+a,stress_K=300+a)
    add('warpage_curvature','Thin-film biaxial Stoney equation',a*.06,biaxial_modulus_Pa=1e11,substrate_thickness_m=.001,film_stress_Pa=a*1e9,film_thickness_m=1e-6)


