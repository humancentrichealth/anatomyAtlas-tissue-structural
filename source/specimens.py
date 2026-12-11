# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Analytic specimen profiles in registered display metres."""
from math import cos, sin, tau, exp
from importlib.util import spec_from_file_location, module_from_spec
import author as a

_path = a.HERE.parents[1] / 'anatomy-wave66/tissue-structural-osteon-r2/author.py'
_spec = spec_from_file_location('historic_osteon', _path)
old = module_from_spec(_spec)
_spec.loader.exec_module(old)

OCHRE=[.80,.66,.43,1]
BONE=[.87,.77,.56,1]
MARROW=[.61,.24,.29,1]
SPONGE=[.89,.70,.43,1]
BLUE=[.29,.56,.67,1]
TEAL=[.29,.73,.70,1]
PURPLE=[.61,.40,.73,1]
RED=[.75,.32,.37,1]
TENDON=[.92,.79,.62,1]

PLANES={
 'transverse-osteon-and-trabecular-arch':[0,1,0,.026],
 'longitudinal-sarcomere-triad-and-enthesis-tidemark':[0,0,1,0],
 'axial-chondron-lacunar-capsule':[0,1,0,.225],
}
SCALE={'osteon':{'originM':[0,0,0],'micrometresPerDisplayMetre':4000},
 'trabecular-arch':{'originM':[.224,-.026,0],'micrometresPerDisplayMetre':5500},
 'chondron':{'originM':[-.24,-.225,0],'micrometresPerDisplayMetre':180},
 'sarcomere':{'originM':[-.24,0,0],'micrometresPerDisplayMetre':12},
 'triad':{'originM':[-.116,0,0],'micrometresPerDisplayMetre':1.4},
 'enthesis':{'originM':[.18,-.224,0],'micrometresPerDisplayMetre':4200}}

def rings(axis, center, rows, n=48, relief=0):
    u,v={'x':(1,2),'y':(0,2),'z':(1,0)}[axis]
    k='xyz'.index(axis)
    out=[]
    for offset,su,sv,ru,rv in rows:
        row=[]
        for i in range(n):
            t=tau*i/n
            shape=1+relief*(.61*cos(3*t+.8)+.39*cos(5*t-.57))
            q=list(center)
            q[k]+=offset
            q[u]+=su+ru*shape*cos(t)
            q[v]+=sv+rv*shape*sin(t)
            row.append(q)
        out.append(row)
    return out

def profile(axis, center, rows, n=48, relief=0):
    return rings(axis, center, [(s,0,0,u,v) for s,u,v in rows], n, relief)

def ellipsoid(center, rx, ry, rz, n=36):
    stages=[]
    for i in range(-7,8):
        angle=i*tau/32
        stages.append((ry*sin(angle),rx*cos(angle),rz*cos(angle)))
    return profile('y',center,stages,n,.045)

def hollow(rows, prefix, axis, center, exterior, interior, n=56, relief=.12):
    """Native outward tissue wall + explicitly inward anatomical lumen."""
    rows.append(a.loft(prefix+'_membrane',profile(axis,center,exterior,n,relief),True,2))
    rows.append(a.loft(prefix+'_interior',profile(axis,center,interior,n,relief)[::-1],True,2))
    rows.append(a.assembly(prefix+'_joined',[(prefix+'-wall',prefix+'_membrane'),
                                            (prefix+'-lumen',prefix+'_interior')]))
    return prefix+'_joined.mesh'

def osteon(rows, cells=False):
    cort=[old.cortical_ring(y,x,z,u,v,r) for y,x,z,u,v,r in old.tissue_profiles() if y<=.035]
    rows.append(a.loft('cortical_outer',cort,True,2))
    lumina=old.vascular_graph(rows)
    lacunae=[]; bodies=[]
    for i,(x,y,z) in enumerate([(-.033,-.028,-.015),(-.016,-.027,.015),(.034,-.022,.016),
                                  (.015,-.015,-.020),(-.032,.020,.016),(.021,.022,-.016)]):
        name=f'osteocyte_lacuna_{i+1}'
        rows.append(a.loft(name,ellipsoid((x,y,z),.0039,.0024,.0020,20)[::-1],True,1))
        lacunae.append(name)
        if cells:
            cell=f'osteocyte_{i+1}'
            rows.append(a.loft(cell,ellipsoid((x,y,z),.00275,.00155,.0013,20),True,1))
            bodies.append((cell.replace('_','-'),cell,PURPLE))
    rows.append(a.assembly('osteonal_chart',[('cortical-matrix','cortical_outer')]+[(k,k) for k in lumina+lacunae]))
    return 'osteonal_chart.mesh',bodies

MARROW_CENTER=(.224,-.026,0)
MARROW_OUT=[(-.060,.056,.038),(-.056,.064,.047),(-.042,.069,.051),(-.016,.065,.049),
            (0,.068,.051),(.022,.067,.045),(.046,.059,.041),(.054,.052,.035)]
MARROW_IN=[(-.043,.026,.025),(-.034,.035,.030),(-.016,.038,.033),
           (0,.040,.032),(.020,.035,.027),(.035,.029,.025),(.040,.022,.020)]

def marrow(rows, occupied=True, fabric=False):
    host=hollow(rows,'trabecular_arch','y',MARROW_CENTER,MARROW_OUT,MARROW_IN,72,.21)
    draw=[('mineralized-cancellous-arch',host,SPONGE)]
    # Physical marrow occupant, held just inside the exact arch interface.
    # Slight inset preserves separately closed solids and provides a measured preparation gap.
    donor=profile('y',MARROW_CENTER,[(s*.998,u*.996,v*.996) for s,u,v in MARROW_IN],72,.21)
    rows.append(a.loft('marrow_occupant',donor,True,2))
    sinusoid=[(-.038,.006,-.001,.004,.003),(-.033,.004,.003,.007,.006),
              (-.019,.001,.004,.008,.007),(0,.002,0,.010,.007),
              (.016,.006,-.003,.0075,.006),(.027,.007,-.003,.006,.0055),
              (.033,.009,-.002,.003,.003)]
    rows.append(a.loft('sinusoid_inner',rings('y',MARROW_CENTER,sinusoid,52,.065)[::-1],True,2))
    rows.append(a.assembly('marrow_with_sinusoid',[('marrow-tissue','marrow_occupant'),
                                                  ('sinusoidal-blood-space','sinusoid_inner')]))
    if occupied:
        draw.append(('hematopoietic-marrow-and-stroma','marrow_with_sinusoid.mesh',MARROW))
    if fabric:
        # Two medullary approaches in the crop carry actual oblique trabecular
        # plates whose different radial elevations bound additional interstrut recesses.
        for sign,token in [(-1,'medial'),(1,'lateral')]:
            center=(MARROW_CENTER[0]+sign*.092,-.026,.008)
            vv=[(-.062,sign*.024,-.032,.009,.011),(-.044,sign*.015,-.024,.012,.016),
                (-.025,sign*.007,-.014,.014,.022),(0,sign*.002,.001,.015,.021),
                (.021,sign*.006,.013,.015,.019),(.040,sign*.016,.022,.013,.016),
                (.061,sign*.025,.031,.010,.010)]
            name=token+'_trabecular_plate'
            rows.append(a.loft(name,rings('y',center,vv,48,.18),True,2))
            draw.append((token+'-oblique-trabecular-plate',name,SPONGE))
    return host,draw

TT_CENTER=(-.116,0,0)
TRIAD_LOCAL={}
def triad(rows):
    # One extracellularly patent T-tubule. Its cut mouths terminate at the
    # two crop faces of a short sarcolemmal invagination.
    outside=[(-.043,.020,.022),(-.038,.018,.020),(-.017,.016,.017),(0,.016,.017),
             (.018,.016,.017),(.038,.019,.020),(.043,.022,.023)]
    inside=[(s,u-.0046,v-.0043) for s,u,v in outside]
    out=profile('z',TT_CENTER,outside,64,.045)
    inn=profile('z',TT_CENTER,inside,64,.045)
    rows.append(a.loft('t_tubule',[*out,*inn[::-1],out[0]],False,1,'linear'))
    parts=[('transverse-tubule','t_tubule',TEAL)]
    TRIAD_LOCAL['triad']=('t_tubule', TT_CENTER)
    for key,x in [('first',-.157),('second',-.074)]:
        name=key+'_terminal_cisterna'
        center=(x,0,0)
        exterior=[(-.047,.011,.013),(-.040,.017,.019),(-.020,.021,.019),(0,.022,.018),
                  (.020,.020,.019),(.039,.017,.018),(.046,.010,.011)]
        interior=[(-.042,.006,.009),(-.035,.012,.014),(-.016,.016,.014),(0,.016,.0135),
                  (.017,.015,.014),(.034,.012,.013),(.041,.006,.007)]
        mesh=hollow(rows,name,'z',center,exterior,interior,64,.04)
        TRIAD_LOCAL[key]=(mesh,center)
        parts.append((key+'-terminal-sr-cisterna',mesh,BLUE))
    return parts

def chondron(rows):
    center=(-.24,-.225,0)
    cartilage=[(-.069,.074,.059),(-.057,.080,.064),(-.030,.081,.064),(0,.078,.062),
               (.033,.075,.060),(.059,.070,.058),(.066,.066,.052)]
    pcm=[(-.040,.026,.023),(-.030,.033,.027),(-.012,.034,.027),(0,.034,.028),
         (.017,.032,.027),(.029,.030,.024),(.035,.022,.020)]
    chart=hollow(rows,'hyaline_matrix','y',center,cartilage,pcm,72,.09)
    pcm_outer=[(s*.992,u*.985,v*.985) for s,u,v in pcm]
    pcm_inner=[(-.029,.016,.014),(-.018,.022,.018),(0,.023,.019),
               (.014,.022,.018),(.023,.019,.016),(.028,.015,.013)]
    capsule=hollow(rows,'pericellular_matrix','y',center,pcm_outer,pcm_inner,72,.09)
    rows.append(a.loft('chondrocyte',ellipsoid(center,.0215,.0265,.0175,50),True,2))
    return [('hyaline-cartilage-matrix',chart,BLUE),('pericellular-matrix',capsule,TEAL),
            ('chondrocyte','chondrocyte',PURPLE)]

def sarcomere(rows):
    parts=[]
    cx=-.248
    for i,z_line in enumerate([-.097,.097]):
        name=f'z_disc_{i}'
        rr=[(-.004,.052,.035),(-.002,.055,.036),(.002,.055,.036),(.004,.052,.035)]
        rows.append(a.loft(name,profile('y',(cx,z_line,0),rr,56,.115),True,2))
        parts.append((name.replace('_','-'),name,PURPLE))
    for i in range(7):
        x=cx+(i-3)*.0135
        for j,z in enumerate([-.019,.007,.025]):
            if j==2 and i in (0,6):continue
            name=f'thick_myofilament_{i}_{j}'
            rr=[(-.057,.0024,.0023),(-.054,.0031,.0030),(-.031,.0037,.0035),(0,.0039,.0035),
                (.031,.0037,.0035),(.054,.0031,.0030),(.057,.0024,.0023)]
            rows.append(a.loft(name,profile('y',(x,0,z),rr,16,.035),True,1))
            parts.append((name.replace('_','-'),name,RED))
        for j,z in enumerate([-.005,.019]):
            for side in (-1,1):
                name=f'thin_myofilament_{i}_{j}_{side+1}'
                rr=[(-.034,.0018,.0018),(-.029,.0021,.0020),(0,.0022,.0022),(.033,.0017,.0017)]
                rows.append(a.loft(name,profile('y',(x,side*.057,z),rr,16,.03),True,1))
                parts.append((name.replace('_','-'),name,TENDON))
    return parts

def enthesis(rows):
    center=(.180,-.224,0)
    # Measured central stations of intentionally registered adjoining tissue zones.
    zones=[
      ('tensile-tendon',TENDON,[(-.086,.018,.016),(-.073,.023,.019),(-.047,.028,.020),(-.0301,.029,.022)]),
      ('unmineralized-fibrocartilage',TEAL,[(-.030,.029,.022),(-.023,.033,.024),(-.013,.037,.026),(-.0041,.040,.028)]),
      ('mineralized-fibrocartilage',OCHRE,[(-.004,.040,.028),(.006,.044,.032),(.015,.050,.035),(.0249,.055,.038)]),
      ('subentheseal-bone',BONE,[(.025,.055,.038),(.038,.064,.045),(.056,.068,.045),(.068,.065,.042)])]
    parts=[]
    for key,color,profile_rows in zones:
        name=key.replace('-','_')
        rings_=profile('y',center,profile_rows,72,.12)
        for ring in rings_:
            for q in ring:
                q[1]+=.0032*cos(2.1*(q[0]-center[0])/.051)*(1+.30*q[2]/.05)
        rows.append(a.loft(name,rings_,True,2))
        parts.append((key,name,color))
    return parts
