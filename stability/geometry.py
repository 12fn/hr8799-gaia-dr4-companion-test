"""Pre-integration cross-check using independent Kepler projection and REBOUND initial states."""
from math import pi, radians, degrees, sin, cos, sqrt, acos, hypot, dist
from pathlib import Path
import csv
from bench_lib import MJ, ZU, rebound

TOTAL = 1.47
INC, NODE = 26.873, 62.185
PARALLAX = 24.525662  # mas, Table 7 model 1. Only a scale for display.
EXAMPLE = 1229  # 1-based data row

def read_grid():
    with open("tilted_orbits.csv") as f:
        return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]

def angles(row, node):
    assert node in (1,2)
    return (row["inc_deg"], row["Omega_deg"] + 180*(node==2),
            row["w_star_deg"] + 180*(node==1))

def mutual(i, O):
    c = cos(radians(i))*cos(radians(INC))+sin(radians(i))*sin(radians(INC))*cos(radians(O-NODE))
    return degrees(acos(max(-1,min(1,c))))

def star(row, M):
    # Project the star's ellipse in north, east and line-of-sight coordinates.
    e = row["e"]
    E = M
    for _ in range(12):
        E -= (E-e*sin(E)-M)/(1-e*cos(E))
    x,y = cos(E)-e, sqrt(1-e*e)*sin(E)
    w,O,i = map(radians,[row["w_star_deg"],row["Omega_deg"],row["inc_deg"]])
    u,v = cos(w)*x-sin(w)*y, sin(w)*x+cos(w)*y
    a = row["a_au"] * row["mass_mjup"] * MJ/TOTAL
    return a*(cos(O)*u-sin(O)*cos(i)*v), a*(sin(O)*u+cos(O)*cos(i)*v), a*v*sin(i)

def binary(row, node, M):
    i,O,w = map(radians,angles(row,node))
    m = row["mass_mjup"]*MJ
    s = rebound.Simulation()
    s.units = ('yr','AU','Msun')
    s.add(m=TOTAL-m)
    s.add(m=m,a=row["a_au"],e=row["e"],inc=i,Omega=O,omega=w,M=M)
    s.move_to_com()
    return s

def check():
    grid = read_grid()
    assert len(grid)==5746 and sum(r['mass_mjup']>=8 for r in grid)==484
    row = grid[EXAMPLE-1]
    print("data row",EXAMPLE, row)
    err = max(abs(mutual(*angles(r,k)[:2])-r[f"I{k}_deg"]) for r in grid for k in (1,2))
    print("maximum absolute tilt residual (all rows and nodes), deg",err)
    assert err < .006
    print("companion i, node, omega and tilt (deg)")
    for k in (1,2):
        print(k,*angles(row,k),mutual(*angles(row,k)[:2]))
    maxdiff=0
    with open("results/geometry.csv","w") as f:
        out = csv.writer(f)
        out.writerow(["year","M_rad","star_N_au","star_E_au","star_z_au","N_mas","E_mas",
                      "I1_N_au","I1_E_au","I1_z_au","I2_N_au","I2_E_au","I2_z_au"])
        for j in range(-32,33):
            t=2017.5+row["period_yr"]*j/32
            M=radians(row["M0_deg_2017.5"])+2*pi*j/32
            x,y,z=star(row,M)
            a,b=[binary(row,k,M).particles[0].xyz for k in (1,2)]
            maxdiff=max(maxdiff,dist((x,y,z),a),dist((x,y,-z),b))
            out.writerow([t,M,x,y,z,x*PARALLAX,y*PARALLAX,*a,*b])
            if j==0: print("2017.5 star NEz (au)",x,y,z,"NE (mas)",x*PARALLAX,y*PARALLAX)
    print("max 3D residual allowing z reflection (au)",maxdiff)
    print("P for 1.47 total (yr)",binary(row,1,0).orbits()[0].P)
    assert maxdiff < 1e-13

if __name__=="__main__":
    check()
