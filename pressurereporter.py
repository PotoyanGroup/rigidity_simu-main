import numpy as np
import openmm as mm
from openmm import unit
from openmm.app import Simulation
# from openmm.unit import *
class PressureReporter_new(object):
    '''
    PressureReporter reports the reports the pressure tensor for a simulation.
    It's better to set the reportInterval larger than 10000 to avoid performance penalty
    ----------
    file : string
        The file to write to
    reportInterval : int
        The interval (in time steps) at which to write frames
    append : bool
        Whether or not append to existing file
    '''

    def __init__(self, file, reportInterval, append=False):
        self._reportInterval = reportInterval
        if append:
            self._out = open(file, 'a')
        else:
            self._out = open(file, 'w')
        self._hasInitialized = False

    def describeNextReport(self, simulation):
        """Get information about the next report this object will generate.
        Parameters
        ----------
        simulation : Simulation
            The Simulation to generate a report for
        Returns
        -------
        tuple
            A six element tuple. The first element is the number of steps
            until the next report. The next four elements specify whether
            that report will require positions, velocities, forces, and
            energies respectively.  The final element specifies whether
            positions should be wrapped to lie in a single periodic box.
        """
        steps = self._reportInterval - simulation.currentStep%self._reportInterval
        return (steps, True, True, True, True)
            # set True or False for 4 bool variables...
        # return (steps, self._needsPositions, self._needsVelocities, self._needsForces, self._needEnergy) 
    
    def report(self, simulation, state):
        # Do need to import package 'quantities'
        # remove unit calculation because the default units system
        # --- first row for convenience of read data
        if not self._hasInitialized:
            self._hasInitialized = True
            print('#"Step"\t"sxx"\t"syy"\t"szz"\t"sxy"\t"sxz"\t"syz"\t"kxx"\t"kyy"\t"kzz"\t"kxy"\t"kxz"\t"kyz"', file=self._out)
        
        # --- get mass of all particles ()
        sys= simulation.system
        nP= sys.getNumParticles()
        masses= np.zeros(nP)
        for i in range(nP):
            masses[i]= sys.getParticleMass(i)._value
        # masses= masses*u_mass # if you need append unit on "masses", this process is necessary now...
        
        # --- get vol & calculate stress tensor
        boxVec = state.getPeriodicBoxVectors(asNumpy=True)._value # [nm]
        vol = boxVec[0][0] * boxVec[1][1] * boxVec[2][2] # 
        sTens_kin= self._compute_stressTensor_kin(state, masses)/vol
        sTens_vir= self._compute_stressTensor_vir(simulation.context, state)/vol
        sTens_v= sTens_vir 
        sTens_k= sTens_kin 
        
        print(simulation.currentStep, sTens_v[0],sTens_v[1],sTens_v[2],sTens_v[3],sTens_v[4],sTens_v[5], \
            sTens_k[0],sTens_k[1],sTens_k[2],sTens_k[3],sTens_k[4],sTens_k[5], sep='\t', file=self._out)
        
        if hasattr(self._out, 'flush') and callable(self._out.flush):
            self._out.flush()
            
    def _compute_stressTensor_kin(self, st: mm.State, masses):
        # output: 6 components of kinetic stress tensor
            # return -m*v^2 , because of positive pressure ~ negative stress tensor
            # without divide by volume

        velos = st.getVelocities(asNumpy=True)._value
        sTens_kin= np.zeros(6)
        sTens_kin[0]= np.sum(masses*velos[:,0]*velos[:,0])
        sTens_kin[1]= np.sum(masses*velos[:,1]*velos[:,1])
        sTens_kin[2]= np.sum(masses*velos[:,2]*velos[:,2])
        sTens_kin[3]= np.sum(masses*velos[:,0]*velos[:,1])
        sTens_kin[4]= np.sum(masses*velos[:,0]*velos[:,2])
        sTens_kin[5]= np.sum(masses*velos[:,1]*velos[:,2])
    
        return -sTens_kin 
    
    def _compute_stressTensor_vir(self, ct: mm.Context, st: mm.State, scale=0.0001, indC=[[0,0],[1,1],[2,2],[0,1],[0,2],[1,2]]):
        # output: 6 components of kinetic stress tensor
        # e.g. [0,1] ~ [x,y] ~ shear in x direction, amplitude depends on y
            # return dU / scale,  because of positive pressure ~ negative stress tensor ~ inflate stress ~ negative dU
            # need to be divided by volume
        
        posis = st.getPositions(asNumpy=True)._value
        boxVec = st.getPeriodicBoxVectors(asNumpy=True)._value
        U0 = ct.getState(getEnergy=True).getPotentialEnergy()._value
        
        sTens_vir= np.zeros(len(indC))
        for i, inds in enumerate(indC):
            ind1= inds[0] # changed coordinate
            ind2= inds[1] # depend coordinate

            boxVecS = boxVec.copy() # copy without unit
            boxVecS[:,ind1]+= scale* boxVecS[:,ind2]
            # boxVecS[ind2,:]+= scale* boxVecS[ind1,:] # !? why it's different than positions?
            posiS= posis.copy()
            posiS[:,ind1]+= scale* posis[:,ind2] 
            # --- set to disturbed position
            ct.setPeriodicBoxVectors(*boxVecS)
            ct.setPositions(posiS)
                # ct.applyConstraints(1E-6) # ? unknown
            U1 = ct.getState(getEnergy=True).getPotentialEnergy()._value
                # getPotentialEnergy() has a minimum accuracy 0.125... -> increase precision for CUDA
                    # platformProp = {'Precision': 'mixed'}
            dU = U1 - U0 
            sTens_vir[i] = dU / scale 
        
        # --- set to origin position
        ct.setPeriodicBoxVectors(*boxVec)
        ct.setPositions(posis)
        return sTens_vir

    def __del__(self):
        self._out.close()
        
class PressureReporter(object):
    '''
    PressureReporter reports the reports the pressure tensor for a simulation.
    It's better to set the reportInterval larger than 10000 to avoid performance penalty
    ----------
    file : string
        The file to write to
    reportInterval : int
        The interval (in time steps) at which to write frames
    append : bool
        Whether or not append to existing file
    '''

    def __init__(self, file, reportInterval, append=False):
        self._reportInterval = reportInterval
        if append:
            self._out = open(file, 'a')
        else:
            self._out = open(file, 'w')
        self._hasInitialized = False

    def describeNextReport(self, simulation):
        """Get information about the next report this object will generate.
        Parameters
        ----------
        simulation : Simulation
            The Simulation to generate a report for
        Returns
        -------
        tuple
            A six element tuple. The first element is the number of steps
            until the next report. The next four elements specify whether
            that report will require positions, velocities, forces, and
            energies respectively.  The final element specifies whether
            positions should be wrapped to lie in a single periodic box.
        """
        steps = self._reportInterval - simulation.currentStep%self._reportInterval
        return (steps, True, True, True, True)
            # set True or False for 4 bool variables...
        # return (steps, self._needsPositions, self._needsVelocities, self._needsForces, self._needEnergy) 
    
    def report(self, simulation, state):
        """Generate a report.
        Parameters
        ----------
        simulation : Simulation
            The Simulation to generate a report for
        state : State
            The current state of the simulation
        """
        system: mm.System = simulation.system
        if not self._hasInitialized:

            self._hasInitialized = True
            print('#"Step"\t"pxx"\t"pxy"\t"pxz"\t"pyx"\t"pyy"\t"pyz"\t"pzx"\t"pzy"\t"pzz"', file=self._out)

        forces    = state.getForces(asNumpy=True)
        positions = state.getPositions(asNumpy=True)
        
        tensor = np.zeros([3,3])
        for i in range(len(forces)):
            tensor += np.outer(positions[i], forces[i])
        tensor=-tensor/2
         
        #velocities = state.getVelocities(asNumpy=True)
        #V         = state.getPeriodicBoxVolume()/(nanometers**3)
        #E_kin = np.zeros([3,3])
        #for i in range(len(velocities)):
        #    mv     = system.getParticleMass(i)*velocities[i]
        #    E_kin += 1/2* np.outer(mv, velocities[i])
        #tensor = (2/V)*(E_kin-tensor)

        print(simulation.currentStep, tensor[0][0], tensor[0][1], tensor[0][2], tensor[1][0], tensor[1][1], tensor[1][2], tensor[2][0], tensor[2][1], tensor[2][2],sep='\t', file=self._out)

        if hasattr(self._out, 'flush') and callable(self._out.flush):
            self._out.flush()

    def __del__(self):
        self._out.close()
        
class PressureReporterDiag(object):
    '''
    PressureReporter reports the reports the pressure tensor for a simulation.
    It's better to set the reportInterval larger than 10000 to avoid performance penalty
    ----------
    file : string
        The file to write to
    reportInterval : int
        The interval (in time steps) at which to write frames
    append : bool
        Whether or not append to existing file
    '''

    def __init__(self, file, reportInterval, append=False):
        self._reportInterval = reportInterval
        if append:
            self._out = open(file, 'a')
        else:
            self._out = open(file, 'w')
        self._hasInitialized = False
        
    def _compute_anisotropic_pressure(self, context: mm.Context, state: mm.State, indexes):
        '''
        Compute the anisotropic pressure of a rectangular system
        '''
        box = state.getPeriodicBoxVectors(asNumpy=True)
        positions = state.getPositions(asNumpy=True)
        volume = box[0][0] * box[1][1] * box[2][2]
        p_kinetic = (2 * state.getKineticEnergy() / 3 / volume)
        scale = 0.0001
        pressures = []
        for index in indexes:
            scale_array = np.array([1.0, 1.0, 1.0])
            scale_array[index] = 1 + scale

            box_scaled = box._value.copy()
            box_scaled[index][index] = box_scaled[index][index] * (1 + scale)

            context.setPeriodicBoxVectors(*box_scaled)
            context.setPositions(positions * scale_array)
            context.applyConstraints(1E-6)
            U1 = context.getState(getEnergy=True).getPotentialEnergy()

            scale_array[index] = 1 - scale
            box_scaled[index][index] = box_scaled[index][index] / (1 + scale) * (1 - scale)

            context.setPeriodicBoxVectors(*box_scaled)
            context.setPositions(positions * scale_array)
            context.applyConstraints(1E-6)
            U_1 = context.getState(getEnergy=True).getPotentialEnergy()

            dU = (U1 - U_1) #* unit.item
            dV = 2 * scale * volume
            p_virial = -(dU / dV)

            #pressures.append(p_kinetic + p_virial)
            pressures.append(p_virial)
            
        context.setPeriodicBoxVectors(*box)
        context.setPositions(positions)

        return pressures

    def describeNextReport(self, simulation):
        """Get information about the next report this object will generate.
        Parameters
        ----------
        simulation : Simulation
            The Simulation to generate a report for
        Returns
        -------
        tuple
            A six element tuple. The first element is the number of steps
            until the next report. The next four elements specify whether
            that report will require positions, velocities, forces, and
            energies respectively.  The final element specifies whether
            positions should be wrapped to lie in a single periodic box.
        """
        steps = self._reportInterval - simulation.currentStep%self._reportInterval
        return (steps, True, False, True, True)

    def report(self, simulation, state):
        """Generate a report.
        Parameters
        ----------
        simulation : Simulation
            The Simulation to generate a report for
        state : State
            The current state of the simulation
        """
        system: mm.System = simulation.system
        if not self._hasInitialized:

            self._hasInitialized = True
            print('#"Step"\t"pxx"\t"pyy"\t"pzz"', file=self._out)

        pressures = self._compute_anisotropic_pressure(simulation.context, state, [0,1,2])
        
        print(simulation.currentStep, pressures[0], pressures[1], pressures[2], sep='\t', file=self._out)

        if hasattr(self._out, 'flush') and callable(self._out.flush):
            self._out.flush()

    def __del__(self):
        self._out.close()
