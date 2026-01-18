import os
import sys
import numpy as np
# Generate particle cloud
if not os.path.exists('cloud.data'):
	sys.path.append('')
	from cloudparticlespy import CloudParticles

	# All units are in CGS
	cObj = CloudParticles(domain=[0, 200.0, 0, 10, 0, 10])
	cObj.psd_volume(cu=1.01, dref=1.0, pref=0.5)    
	cObj.psd_numerical()
	cObj.plot_distribution(scale_diameter=1)
	cObj.place_particles(boundary='fff', display_output=True)
	cObj.write_dataFile(name='cloud.data', density=2.65)

# Settle particle cloud to form sample
# os.system('mpiexec -n 4 liggghts < generate_sample.in')