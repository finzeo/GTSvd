#! /usr/bin/env python

import sys, json, os
import xml.etree.ElementTree as ET

## Read the JSON data file
djson = './data.json'
has_runid = 'RUNID' in os.environ
if has_runid:
    runid = os.environ['RUNID']
    djson = '../PROC/pyopt/data-%s.json' % runid
f = open(djson,'r') 
data = json.load(f)

## Read the CS XML data file
xml = ET.parse('./setupbase.xml')
z = xml.getroot()

## Find the parent
if "Dt" in data:
    Dt = z.find('.//time_step_ref')
    Dt.text = '%.12f' % data["Dt"]

## Viscosity
def set_prop(z,prop,label,data):
    if label in data:
        fp = z.find('.//fluid_properties')
        for child in fp:
            if child.tag=='property':
                if child.attrib['name']==prop:
                    visc=child
                    break
        assert(visc!=None)
        v = visc.find('./initial_value')
        v.text = '%.12f' % data[label]

set_prop(z,'molecular_viscosity','visco',data)
set_prop(z,'thermal_conductivity','kf',data)
set_prop(z,'density','rhof',data)
        
## Find the parent
if "gbody" in data:
    Dt = z.find('.//gravity_z')
    Dt.text = '%.12f' % data["gbody"]

tol = 1e-6
assert("peri" in data)
if "perix" in data and data["perix"]==1:
    ## Periodicity
    L = data["Lvec"][0]
    m = z.find('.//periodicity/face_periodicity/translation/translation_x')
    m.text = "{:20.15f}".format(L)
    m = z.find('.//periodicity/face_periodicity/selector')
    m.text = "x<{:20.15f} or x>{:20.15f}".format(L*tol,L*(1-tol))
elif "peri" in data and data["peri"]==1:
    ## Periodicity
    Lz = data["Lz"]
    m = z.find('.//periodicity/face_periodicity/translation/translation_z')
    m.text = "{:20.15f}".format(data["Lz"])
    m = z.find('.//periodicity/face_periodicity/selector')
    m.text = "z<{:20.15f} or z>{:20.15f}".format(Lz*tol,Lz*(1-tol))
else:
    m = z.find('.//solution_domain')
    ## Find the periodicity element
    q = m.find('./periodicity')
    ## Remove the entry
    m.remove(q)
    ET.SubElement(m,'periodicity')
    
m = z.find('.//solution_domain/meshes_list/mesh')
m.attrib['path'] = os.getcwd() + '/../MESH/meshes/%s' % data['mesh']
m.attrib['name'] = "mesh.cgns"

## Freq for postprocessing
if "npost" in data:
    npost = z.find('./analysis_control/output/writer/frequency')
    npost.text = '%.d' % data["npost"]

## Number of time steps
if "nstep" in data:
    nstep = z.find('.//time_parameters/iterations')
    nstep.text = '%.d' % data["nstep"]

## Compute velocity field
m = z.find('.//start_restart/frozen_field')
m.set('status','off')

## xmll = 'setup-%s.xml' % runid
xmll = 'setup.xml'
xml.write(xmll)
