"""Hand calculations used in the design report (N, mm, MPa unless stated).

The report distinguishes dimensions in the files from proposed sizes and assumptions.
Run:  python design_checks.py
"""
from math import pi, sqrt

def show(title, **kw):
    print(f"\n{title}")
    for k, v in kw.items(): print(f"  {k:34s} {v:.4g}")

# ---------------------------------------------------------------- sizing
D_air, D_wat, d_rod, s = 75., 50., 21., 89.
A_air, A_wat, A_rod = (pi*d*d/4 for d in (D_air, D_wat, d_rod))
A_ret = A_air - A_rod
for p in (.40, A_wat/A_air, .60):
    show(f"Supply {p} MPa", thrust_N=p*A_air, return_N=p*A_ret, stall_MPa=p*A_air/A_wat)
p = .60; F = p*A_air; Fr = p*A_ret; pw = p*A_air/A_wat
atm = .1013
for bore in (40, 50, 63):
    area = pi*bore**2/4
    show(f"Water bore {bore} mm", ratio=A_air/area, stall_MPa=F/area,
         litres_per_stroke=area*s/1e6, litres_per_minute=30*area*s/1e6)
show("Static working cases only", tee_rating_MPa=1., excess_MPa=pw-1.,
     reduced_case_headroom_MPa=1.-.4*A_air/A_wat, projected_piston_area_mm2=2163.96/p,
     piston_load_fraction=2163.96/F, rod_tip_factor=275/61.456, buckling_kN=20.74885*2651/1000)
show("Stroke and air demand", swept_L=A_wat*s/1e6, flow_at_30cpm_L_per_min=30*A_wat*s/1e6,
     air_per_cycle_L=(A_air+A_ret)*s/1e6, free_air_per_cycle_L=(A_air+A_ret)*s/1e6*(p+atm)/atm,
     free_air_per_min_L=30*(A_air+A_ret)*s/1e6*(p+atm)/atm)

# ---------------------------------------------------------------- unvented space behind the water piston
V0 = (A_wat-A_rod)*2.9 + pi/4*(45**2-21**2)*11          # suction end: gap + open recess
V1 = V0 + (A_wat-A_rod)*s
show("Closed space behind the water piston (isothermal, assumed 2.9 mm minimum gap)", V_min_cm3=V0/1e3, V_max_cm3=V1/1e3, ratio=V1/V0,
     drag_on_delivery_N=atm*(1-V0/V1)*(A_wat-A_rod), p_return_gauge_MPa=atm*(V1/V0-1),
     F_return_N=atm*(V1/V0-1)*(A_wat-A_rod))

# ---------------------------------------------------------------- barrels, tie bars, plate
hoop = lambda p, di, do: p*(do**2+di**2)/(do**2-di**2)
show("Barrels (Lame, inner surface) and tie bars", air=hoop(p, 75, 80), water=hoop(pw, 50, 60),
     n_air=45/hoop(p, 75, 80), n_water=45/hoop(pw, 50, 60), tie_bar_N=F/4, tie_bar_MPa=F/4/20.1)
q, a, b, t = F/4, 12.5, 100., 10.                        # strip between the 55 and 80 mm bolt squares
I = b*t**3/12
show("Mounting plate strip", sigma=6*q*a/(b*t*t), w_plasticised_PVC=q*a**3/(3*6*I),
     w_rigid_PVC=q*a**3/(3*3000*I), w_6061=q*a**3/(3*69000*I))
show("Outlet tee", push_out_N=pw*pi/4*21**2, pilot_gap_mm=21-20.955)

# ---------------------------------------------------------------- O-rings
def gland(name, bore, bottom, w, area):
    L = (bore-bottom)/2
    show(f"Gland: {name}", depth=L, squeeze_pct=100*(1-L/w), fill_pct=100*(pi*w*w/4)/area)
gland("air piston, as modelled", 75, 71.35, 2.65, pi*1.325**2/2+2.65*.5)
# Area between the barrel and an R1 arc from 210 to 330 degrees (Fig. on glands).
water_area = pi/3 + sqrt(3)/4
gland("water piston, as modelled", 50, 48., 2.65, water_area)
gland("air piston, proposed", 75, 70.6, 2.65, 3.6*2.2)
gland("water piston, proposed", 50, 45.6, 2.65, 3.6*2.2)

# ---------------------------------------------------------------- piston joint
A_sh = pi/4*(20**2-13**2); A_sp = pi/4*(12**2-5**2); A_th = .75*pi*5.35*7
show("Piston joint at 0.60 MPa", shoulder_MPa=F/A_sh, spigot_return_MPa=Fr/A_sp,
     screw_return_MPa=Fr/20.1, thread_shear_MPa=Fr/A_th, n_thread_lib=.577*55.1/(Fr/A_th), n_thread_T6=.577*275/(Fr/A_th),
     preload4kN_thread=4000/A_th, preload4kN_spigot=4000/A_sp, torque_Nm=.2*4000*6/1000)

# ---------------------------------------------------------------- rod buckling
def column(tag, d, L, E, sy, K=2.):
    A = pi*d*d/4; I = pi*d**4/64; lam = K*L/(d/4); lc = sqrt(2*pi**2*E/sy)
    show(f"Column: {tag}", slenderness=lam, transition=lc, euler_kN=pi**2*E*I/(K*L)**2/1e3,
         johnson_kN=A*sy*(1-sy*lam**2/(4*pi**2*E))/1e3)
column("released rod, 6061 library", 21, 164.7, 69e3, 55.1)
column("released rod, 6061-T6", 21, 164.7, 69e3, 275)

# ---------------------------------------------------------------- drilling AISI 304
n = lambda v, d: 1000*v/pi/d
show("Drilling in O0001", target_n_6p6=n(15, 6.6), posted_feed_6p6=.071*720,
     target_n_19=n(15, 19), posted_feed_19=.152*250)
show("Cap dimensions", drawing_guide_length=25-9.9-9.53,
     posted_seat_depth=25-15, posted_guide_length=15-9.53,
     axial_level_error=(25-15)-9.9, guide_before_ream=2*(4.4+6),
     radial_stock=(21-20.8)/2, seat_diameter=2*(17.5+12.5),
     seal_housing=2*(7.5+10), hole_pitch=2*27.5)
