# Submission to HTCondor of the steps that prepare and run the fit: render.py, convert.py and fit.py
# call submit() when given --condor. LPC only.
#
# A job runs in the standalone Combine container on CVMFS: Combine and ROOT come with the image, and only
# the files of the job are sent, not a CMSSW area. The image is tagged 'latest': the Combine version in use
# is printed at the beginning of every job.
import os

image = '/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/cms-cloud/combine-standalone:latest'

def submit(name, commands, inputs, outputs, memory, cpus):
    """
    Submits one job. To be called from the analysis folder.
    name:     name of the job; its script, description and logs go to logs/condor/<name>/
    commands: shell commands, run one after the other in the job folder
    inputs:   files and folders sent to the job, as paths from the analysis folder
    outputs:  files and folders brought back, as paths from the analysis folder
    memory:   in MB
    cpus:     number of cores
    The job folder has the layout of the analysis folder: inputs and outputs keep their paths, so the
    commands are the ones that would be run here, and the outputs come back where they would be written here.
    """
    folder = 'logs/condor/'+name
    os.system('mkdir -p '+folder)
    os.system('rm -f '+folder+'/*')

    script = open(folder+'/job.sh', 'w')
    script.write('#!/usr/bin/env bash\n')
    script.write('echo "Starting job on $(date), on $(hostname)"\n')
    script.write('combine --version 2>&1 | grep -m2 "<<<"\n')
    for command in commands:
        script.write('echo "'+command.replace('"', '\\"')+'"\n')
        script.write(command+'\n')
    script.close()
    os.system('chmod +x '+folder+'/job.sh')

    jdl = open(folder+'/job.submit', 'w')
    jdl.write('universe = vanilla\n')
    jdl.write('executable = '+folder+'/job.sh\n')
    jdl.write('+SingularityImage = "'+image+'"\n')
    jdl.write('should_transfer_files = YES\n')
    jdl.write('when_to_transfer_output = ON_EXIT\n')
    jdl.write('preserve_relative_paths = True\n')
    jdl.write('transfer_input_files = '+', '.join(inputs)+'\n')
    jdl.write('transfer_output_files = '+', '.join(outputs)+'\n')
    jdl.write('output = '+folder+'/job.stdout\n')
    jdl.write('error = '+folder+'/job.stderr\n')
    jdl.write('log = '+folder+'/job.log\n')
    jdl.write('request_memory = '+str(memory)+'\n')
    jdl.write('request_cpus = '+str(cpus)+'\n')
    jdl.write('JobBatchName = '+name+'\n')
    jdl.write('queue 1\n')
    jdl.close()

    print('Submitting', name)
    os.system('condor_submit '+folder+'/job.submit')
