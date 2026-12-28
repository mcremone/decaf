# Grid proxy, needed to query the dataset catalogue. Requires a grid certificate in ~/.globus
# and its pass phrase in $HOME/private/$USER.txt.
#
# At coffea-casa (image "Coffea 2026.04.0"):
# - the certification authorities of the image do not include the one issuing current CERN grid
#   certificates ("CERN Grid Certification Authority 2"), so the ones on CVMFS are used. Only for
#   this command: with X509_CERT_DIR exported, files can no longer be read through XCache.
# - the voms-proxy-init of the image crashes, so the Java client on CVMFS is used.
#
# At Purdue AF the proxy is written in the work area, which the Dask Gateway workers mount (they do
# not see /tmp), with the standard client.
#
# At lxplus the proxy is written in the user's EOS area, which the HTCondor workers mount (they do
# not see /tmp of the login node), with the standard client. The software is an LCG release on
# CVMFS (coffea 2026.5.0, dask_lxplus), sourced after the proxy is made, and the packages installed
# with `pip install --user` go to EOS too, so that nothing but the pass phrase lives on AFS.
if [ -d /work/users/$USER ]; then
    export X509_USER_PROXY=/work/users/$USER/x509up_u$(id -u)
    cat $HOME/private/$USER.txt | voms-proxy-init --rfc --voms cms -valid 192:00 -pwstdin
elif [[ $(hostname) == lxplus* ]]; then
    export X509_USER_PROXY=/eos/user/${USER:0:1}/$USER/x509up_u$(id -u)
    cat $HOME/private/$USER.txt | voms-proxy-init --rfc --voms cms -valid 192:00 -pwstdin
    source /cvmfs/sft.cern.ch/lcg/views/LCG_110/x86_64-el9-gcc13-opt/setup.sh
    export PYTHONUSERBASE=/eos/user/${USER:0:1}/$USER/.local
elif [[ $(hostname) == cmslpc* ]]; then
    # At the LPC this file is sourced inside the coffea container, opened from this folder with
    #     ./shell coffeateam/coffea-almalinux9:2026.7.0-py3.13
    # (./shell is written by the bootstrap.sh of https://github.com/CoffeaTeam/lpcjobqueue).
    # The proxy is made before opening the container, with the standard client, and stays in the
    # home folder, where lpcjobqueue takes it for the workers:
    #     cat $HOME/private/$USER.txt | voms-proxy-init --rfc --voms cms -valid 192:00 -pwstdin
    export X509_USER_PROXY=$HOME/x509up_u$(id -u)
else
    cat $HOME/private/$USER.txt | X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates java -XX:+UseSerialGC -Xmx16m -cp "$(ls -1 /cvmfs/grid.cern.ch/alma9-ui-current/var/lib/voms-clients-java/lib/*.jar | tr '\n' ':')" org.italiangrid.voms.clients.VomsProxyInit -voms cms --valid 140:00 --pwstdin
fi
# Packages installed with `pip install --user` (the directory follows the Python version in use),
# in front of what is already set (the LCG release at lxplus is found through PYTHONPATH).
export PYTHONPATH=$(python -m site --user-site)${PYTHONPATH:+:$PYTHONPATH}
# The analysis folder, so that scripts in its subfolders can import from data/ and libs/
# (e.g. macros/list.py). To be sourced from the top folder of the repository.
export PYTHONPATH=$PWD/analysis:$PYTHONPATH
# Keep warnings visible while porting to the current coffea.
#export PYTHONWARNINGS="ignore"
# One thread per process in the numerical libraries. The workers have one core each; without this
# limit the same run at Purdue AF took twice as long (reading 6 million events from the column
# cache: 269 s, against 119 s with the limit). The workers of the clusters created by run.py
# ('gateway', 'lxplus') receive the environment variables of this session.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Memory that Python has freed goes back to the system. Without this the workers of a long run grow
# until Dask pauses them at 80% of their memory limit and the run stalls (670 million events at
# lxplus: 192 of 200 workers paused at 2.4 of 3 GiB, of which 1.4 GiB was free memory not given back).
export MALLOC_TRIM_THRESHOLD_=65536

# Time a Dask worker waits for the scheduler to answer its first call (default 30 s). With 200
# workers starting together at the LPC, 59 gave up at the default and their jobs ended.
export DASK_DISTRIBUTED__COMM__TIMEOUTS__CONNECT=300s
