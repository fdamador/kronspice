import math
W,H=1500,1020
o=[]
def a(s): o.append(s)
a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">')
a('<rect width="100%" height="100%" fill="#ffffff"/>')
a('<defs><marker id="ar" markerWidth="10" markerHeight="10" refX="8" refY="3" orient="auto"><path d="M0,0 L8,3 L0,6 z" fill="#333"/></marker></defs>')
def t(x,y,s,sz=15,w="normal",anc="middle",c="#222"):
    a(f'<text x="{x}" y="{y}" font-size="{sz}" font-weight="{w}" text-anchor="{anc}" fill="{c}">{s}</text>')
def r(x,y,w,h,f,s="#333",rx=6,sw=1.5):
    a(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{f}" stroke="{s}" stroke-width="{sw}"/>')
def l(x1,y1,x2,y2,c="#333",w=2,arr=False,dash=None):
    a(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"'+(' marker-end="url(#ar)"' if arr else '')+(f' stroke-dasharray="{dash}"' if dash else '')+'/>')
t(W/2,36,"Magnet motor experiment: design diagram (draft 1)",24,"bold")
t(W/2,60,"One shared axle: drive motor → generator A → repelling-magnet stage B. Defaults marked * are placeholders until you choose.",14,c="#555")
# side view
ay=230
t(90,105,"SIDE VIEW",14,"bold","start",c="#555")
l(170,ay,1420,ay,"#666",10)  # axle
t(1430,ay+5,"axle",13,anc="start",c="#555")
# bearings
for bx in (447,1380):
    r(bx-14,ay-22,28,44,"#ddd",rx=3); t(bx,ay+40,"bearing",11,c="#666")
# mains + analyzer
r(40,300,120,60,"#f4f4f4"); t(100,325,"Mains*",14,"bold"); t(100,345,"120 V, 60 Hz, 1-ph",11)
r(40,400,120,100,"#fff4d6","#b8860b"); t(100,422,"Meter 1",14,"bold"); t(100,440,"power analyzer",11)
for i,s in enumerate(["V, A (rms)","W (true power)","VA → kVA","PF = W/VA"]): t(100,458+i*13,s,11)
l(100,360,100,400,"#b8860b",2)
l(160,450,200,450,"#b8860b",2); l(200,450,200,300,"#b8860b",2,True)
# drive motor
r(190,170,120,120,"#dbe8f7","#2b5c9e"); t(250,215,"DRIVE",15,"bold"); t(250,233,"MOTOR",15,"bold"); t(250,253,"induction motor*",11); t(250,268,"(the true motor)",11)
# torque meter
r(345,200,70,60,"#eee","#666"); t(380,225,"Meter 2",12,"bold"); t(380,240,"torque, rpm",10); t(380,252,"(optional)",10)
# stage A
ax0=480
r(ax0,140,300,180,"#e8f3e6","#3c7a34",rx=10)
t(ax0+150,162,"STAGE A: GENERATOR",15,"bold")
r(ax0+40,175,220,110,"#f6f6f6","#777"); t(ax0+150,195,"soft-steel stator, 12 teeth",12)
t(ax0+150,212,"12 pickup coils (not driven)",12)
r(ax0+80,ay-15,140,30,"#c94040","#822",rx=4); t(ax0+150,ay+5,"rotor: 12 magnets",11,c="#fff")
t(ax0+150,272,"magnets pull into steel teeth",11,c="#3c7a34")
# A output
l(ax0+150,320,ax0+150,400,"#3c7a34",2,True)
t(ax0+160,365,"12 coils in series*",11,anc="start")
r(ax0+70,400,160,100,"#fff4d6","#b8860b"); t(ax0+150,422,"Meter 3",14,"bold"); t(ax0+150,440,"coil output",11)
for i,s in enumerate(["V, A (rms)","W (true power)","VA, PF"]): t(ax0+150,458+i*13,s,11)
l(ax0+150,500,ax0+150,530,"#3c7a34",2,True)
r(ax0+90,530,120,44,"#eee"); t(ax0+150,550,"LOAD*",13,"bold"); t(ax0+150,566,"resistor bank",11)
# stage B
bx0=880
r(bx0,140,300,180,"#f3e6f0","#86357a",rx=10)
t(bx0+150,162,"STAGE B: REPELLING MAGNETS",15,"bold")
r(bx0+40,175,220,110,"#f6f6f6","#777"); t(bx0+150,195,"stator: 12 magnets",12)
r(bx0+80,ay-15,140,30,"#c94040","#822",rx=4); t(bx0+150,ay+5,"rotor: 12 magnets",11,c="#fff")
t(bx0+150,272,"like poles face: N↔N, S↔S",11,c="#86357a")
t(bx0+150,300,"push sized = A's full-load drag",11,c="#86357a")
# shaft dot
t(1080,365,"Same axle: A and B turn together",13,anc="start",c="#555")
t(1080,383,"at the motor's speed.",13,anc="start",c="#555")
# end views
def ring(cx,cy,title,stator_kind):
    t(cx,640,title,15,"bold")
    R_out,R_in=175,135
    a(f'<circle cx="{cx}" cy="{cy}" r="{R_out}" fill="#e6e6e6" stroke="#555" stroke-width="2"/>')
    a(f'<circle cx="{cx}" cy="{cy}" r="{R_in-28}" fill="#fff" stroke="#555"/>')
    for k in range(12):
        th=math.radians(90-30*k)
        if stator_kind=="steel":
            # tooth + coil
            x1,y1=cx+(R_in-25)*math.cos(th),cy-(R_in-25)*math.sin(th)
            x2,y2=cx+R_out*math.cos(th),cy-R_out*math.sin(th)
            a(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#8a8a8a" stroke-width="16"/>')
            mx,my=cx+(R_in+5)*math.cos(th),cy-(R_in+5)*math.sin(th)
            a(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="11" fill="none" stroke="#c07a1a" stroke-width="5"/>')
        else:
            mx,my=cx+(R_in-12)*math.cos(th),cy-(R_in-12)*math.sin(th)
            col="#c94040" if k%2==0 else "#3a6fc4"
            a(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="13" fill="{col}" stroke="#333"/>')
            t(mx,my+4,"N" if k%2==0 else "S",11,"bold",c="#fff")
        # rotor magnets
        rr=R_in-55
        mx,my=cx+rr*math.cos(th),cy-rr*math.sin(th)
        col="#c94040" if k%2==0 else "#3a6fc4"
        a(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="13" fill="{col}" stroke="#333"/>')
        t(mx,my+4,"N" if k%2==0 else "S",11,"bold",c="#fff")
    a(f'<circle cx="{cx}" cy="{cy}" r="46" fill="#ccc" stroke="#555"/>')
    a(f'<circle cx="{cx}" cy="{cy}" r="10" fill="#666"/>')
    a(f'<path d="M {cx+30} {cy-55} A 62 62 0 0 1 {cx+58} {cy-20}" fill="none" stroke="#333" stroke-width="2" marker-end="url(#ar)"/>')
t(90,620,"END VIEWS (looking along the axle)",14,"bold","start",c="#555")
ring(330,830,"Stage A: 12 rotor magnets, 12 steel teeth with coils","steel")
ring(820,830,"Stage B: 12 rotor magnets facing 12 stator magnets","mag")
# legend
lx=1090
t(lx,660,"Legend",14,"bold","start")
items=[("#c94040","circle","N pole facing the air gap"),("#3a6fc4","circle","S pole facing the air gap"),("#8a8a8a","rect","soft-steel tooth"),("#c07a1a","ring","pickup coil"),("#b8860b","meter","measurement point")]
for i,(c,k,s) in enumerate(items):
    y=690+i*28
    if k=="circle": a(f'<circle cx="{lx+10}" cy="{y-5}" r="9" fill="{c}"/>')
    elif k=="rect": a(f'<rect x="{lx}" y="{y-12}" width="20" height="12" fill="{c}"/>')
    elif k=="ring": a(f'<circle cx="{lx+10}" cy="{y-5}" r="8" fill="none" stroke="{c}" stroke-width="4"/>')
    else: a(f'<rect x="{lx}" y="{y-13}" width="20" height="14" fill="#fff4d6" stroke="{c}"/>')
    t(lx+32,y,s,13,anc="start")
t(lx,850,"* Defaults to confirm:",13,"bold","start")
for i,s in enumerate(["drive motor type and supply","how the 12 coils are wired","what the coils feed (load)","magnet grade and air gaps"]):
    t(lx+10,872+i*18,"• "+s,12,anc="start")
a('</svg>')
open("/mnt/project-files/magnet-motor/design_diagram_v1.svg","w").write("\n".join(o))
