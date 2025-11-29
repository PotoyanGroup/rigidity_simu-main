An small example of visco-elasticity calculation

# Generated data
After running 'rerun_sTens_t100.py', it will generate following results:
* [filename]_state.log  # state parameters in simulation process
* [filename]_sTens.out  # stress tensor record for long time
* [filename]_traj.dcd   # trajectory after equilibrium

# Calculation
* calcVisc_dpReporter.ipynb
  
Original version of viscosity calculation
  
* calcViscGw_2scale.ipynb
 
Calculate viscosity, relaxation modulus G(t), G'(w), G"(w) with two time-scale data for a single temperature

* calcViscGw_2scale_loopSeq.ipynb
 
Calculate rheologic properties in a loop for multiple temperatures
