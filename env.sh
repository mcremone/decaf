# Grid proxy, needed for DAS queries. Requires a grid certificate in ~/.globus.
cat $HOME/private/$USER.txt | voms-proxy-init -voms cms --valid 140:00 -pwstdin
# Packages installed with `pip install --user` (the directory follows the Python version in use).
export PYTHONPATH=$(python -m site --user-site)
# The analysis folder, so that scripts in its subfolders can import from data/ and libs/
# (e.g. macros/list.py). To be sourced from the top folder of the repository.
export PYTHONPATH=$PWD/analysis:$PYTHONPATH
# Keep warnings visible while porting to the current coffea.
#export PYTHONWARNINGS="ignore"
