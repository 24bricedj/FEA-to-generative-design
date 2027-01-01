import gmsh, math
# GT3-style front upright, left side. mm. x forward, y outboard, z up, wheel bearing at the origin, axle along y
gmsh.initialize(); gmsh.option.setNumber("General.Terminal",0); o=gmsh.model.occ
O=[(30,174),(66,138),(132,128),(132,72),(104,40),(104,-40),(132,-72),(132,-128),(66,-140),(48,-160),(-22,-160),(-62,-128),(-152,-100),(-152,-42),(-100,4),(-94,74),(-58,174)]
y0,y1=-96,20
p=[o.addPoint(x,y0,z) for x,z in O]; l=[o.addLine(a,b) for a,b in zip(p,p[1:]+p[:1])]; f=o.addPlaneSurface([o.addCurveLoop(l)]); v=[q for q in o.extrude([(2,f)],0,y1-y0,0) if q[0]==3]
o.synchronize(); inside=[(66,138),(104,40),(104,-40),(66,-140),(-62,-128),(-100,4)]          # round the inside corners of the outline
E=[e for d,e in gmsh.model.getEntities(1) if any(abs((lambda b:(b[0]+b[3])/2)(gmsh.model.getBoundingBox(1,e))-x)<.1 and abs((lambda b:(b[2]+b[5])/2)(gmsh.model.getBoundingBox(1,e))-z)<.1 for x,z in inside)]
v=o.fillet([v[0][1]],E,[12])
C=lambda x,y,z,dx,dy,dz,r:(3,o.addCylinder(x,y,z,dx,dy,dz,r)); B=lambda x,y,z,a,b,c:(3,o.addBox(x,y,z,a,b,c)); T=[]
T+=[C(0,-200,0,0,400,0,52)]                                                     # wheel bearing
T+=[C(66*math.cos(a),-200,66*math.sin(a),0,400,0,5.25) for a in [math.radians(18+72*k) for k in range(5)]]   # its five bolts
T+=[C(-90,-75,152,160,0,0,8), B(-30,-200,144,32,400,80), C(-14,-200,144,0,400,0,16)]                         # upper ball joint: bolt along x in a clevis
T+=[C(15,-35,-200,0,0,90,16)]                                                    # lower ball joint: cup along z
T+=[C(-130,-60,-200,0,0,220,6), B(-200,-200,-79,83.5,400,17), C(-116.5,-200,-70.5,0,400,0,8.5)]                      # steering arm: bolt along z in a clevis
T+=[C(92,-6,z,80,0,0,6) for z in (-100,100)]                                     # caliper, radial mount
o.cut(v,T); o.synchronize(); V=gmsh.model.getEntities(3); print(len(V),[round(o.getMass(3,q[1])/1000) for q in V],gmsh.model.getBoundingBox(-1,-1)); gmsh.write('gt3_upright.step')
