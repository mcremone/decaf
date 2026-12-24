# Grid proxy, needed to query the dataset catalogue. Requires a grid certificate in ~/.globus
# and its pass phrase in $HOME/private/$USER.txt.
# At coffea-casa (image "Coffea 2026.04.0"):
# - the certification authorities of the image do not include the one issuing current CERN grid
#   certificates ("CERN Grid Certification Authority 2"), so the ones on CVMFS are used. Only for
#   this command: with X509_CERT_DIR exported, files can no longer be read through XCache.
# - the voms-proxy-init of the image crashes, so the Java client on CVMFS is used.
cat $HOME/private/$USER.txt | X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates java -XX:+UseSerialGC -Xmx16m -cp "$(ls -1 /cvmfs/grid.cern.ch/alma9-ui-current/var/lib/voms-clients-java/lib/*.jar | tr '\n' ':')" org.italiangrid.voms.clients.VomsProxyInit -voms cms --valid 140:00 --pwstdin
# Packages installed with `pip install --user` (the directory follows the Python version in use).
export PYTHONPATH=$(python -m site --user-site)
# The analysis folder, so that scripts in its subfolders can import from data/ and libs/
# (e.g. macros/list.py). To be sourced from the top folder of the repository.
export PYTHONPATH=$PWD/analysis:$PYTHONPATH
# Keep warnings visible while porting to the current coffea.
#export PYTHONWARNINGS="ignore"
