import numpy as np
import openmm as mm
from openmm import app
from openmm.unit import *
from pressurereporter import PressureReporter_new

fname='start'
log_step= 10000
plog_step= 200 
run_step= int(1e7) 
platform_name='CPU'  # 'CPU' or 'CUDA'

pdb = app.PDBFile(f"{fname}.pdb")

with open(f"{fname}_system.xml", "r") as f:
    system_xml = f.read()
    
with open(f"{fname}_integrator.xml", "r") as f:
    integrator_xml = f.read()
    
with open(f"{fname}_state.xml", "r") as f:
    state_xml = f.read()
    
system     = mm.XmlSerializer.deserialize(system_xml)
integrator = mm.XmlSerializer.deserialize(integrator_xml)
state      = mm.XmlSerializer.deserialize(state_xml)

platform = mm.Platform.getPlatformByName(platform_name)
sim = app.Simulation(pdb.topology, system, integrator, platform)
sim.context.setState(state)
    
    
sim.reporters.append(app.StateDataReporter(open(f'{fname}_state.log','w'), log_step, \
    step=True,time=True,totalEnergy=True,potentialEnergy=True,temperature=True,density=True,volume=True,speed=True))

sim.reporters.append(PressureReporter_new(f'{fname}_sTens.out', plog_step)) 

sim.step(run_step) 
