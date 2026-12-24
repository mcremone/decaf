#!/usr/bin/env python
###
# Creates metadata/<name>.json.gz: for each dataset, the list of its files, its cross section and
# its number of events. To be run from the analysis folder, after sourcing env.sh (grid proxy for DAS,
# and PYTHONPATH to find data/process.py):
#   python macros/list.py -y 2024 -m 2024
# One entry per dataset:
#   simulation: the dataset name of data/process.py, e.g. TTto4Q_TuneCP5_13p6TeV_powheg-pythia8
#   data:       primary dataset and era, e.g. JetMET0_Run2024C
# Files are read through the XCache of the analysis facility (root://xcache/).
###
import os
import sys
import shutil
import uproot
from data.process import *
from optparse import OptionParser
import json
import gzip

parser = OptionParser()
parser.add_option('-y', '--year', help='year', dest='year')
parser.add_option('-d', '--dataset', help='dataset', dest='dataset')
parser.add_option('-m', '--metadata', help='metadata', dest='metadata')
parser.add_option('-c', '--custom', action='store_true', dest='custom')
parser.add_option('-k', '--skip', help='skip', dest='skip')
parser.add_option('-r', '--remove', action='store_true', dest='remove')
# Optional: site where a copy of the datasets is requested with a Rucio rule, if they are not there
# already (e.g. -t T2_US_Nebraska). Nothing is transferred unless this option is given.
parser.add_option('-t', '--transfer', help='transfer', dest='transfer')
(options, args) = parser.parse_args()


# Patterns of the processed dataset name in DAS, /<primary dataset>/<pattern>*/NANOAOD*
# 2024, NanoAODv15. Checked against DBS on 2026-12-24 for JetMET and the ttbar samples.
# Simulation: the conditions are part of the pattern, to leave out the special productions of the same
# campaign (BTVNanoV15, JMENanoV15, fast simulation); extensions (_ext1, ...) are included.
campaigns = {}
campaigns['2024'] = {
    'MC':   ['RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2'],
    'Data': ['Run2024*MINIv6NANOv15'],
}

# Files from DAS are read through the XCache of the analysis facility
xcache = "root://xcache/"

# DAS client: not in the PATH at coffea-casa
dasgoclient = shutil.which('dasgoclient') or '/cvmfs/cms.cern.ch/common/dasgoclient'

# Custom samples (--custom): storage element and folders where they are looked for, as <folder>/<dataset>.
# To be filled when the signal samples are produced.
eos = "root://dcache-cms-xrootd.desy.de:1094/"
custom = {}
custom['2024'] = []

def find(_list):
  if not _list:
    return []
  files=[]
  print('Looking into',_list)
  for path in _list:
    command='xrdfs '+eos+' ls '+path
    results=os.popen(command).read()
    files.extend(results.split())
  if not any('.root' in _file for _file in files):
    files=find(files)
  return files

xsections={}
for k,v in processes.items():
     if v[1]=='MC':
          if not isinstance(k, str):
               if options.year!=str(k[1]): continue
               xsections[k[0]] = v[2]
          else: 
               xsections[k] = v[2]
     else:
          xsections[k] = -1

if options.skip:
     try:
          os.system('ls '+options.skip)
     except:
          sys.exit('File',options.skip,'does not exist')
          
     skip = []
     corrupted = open(options.skip, 'r')
     for rootfile in corrupted.readlines():
          skip.append(rootfile.strip().split('store')[1])

removed = []
datadef = {}
datasets = []
for dataset in xsections.keys():
     if options.dataset:
          if not any(_dataset in dataset for _dataset in options.dataset.split(',')): continue
     xs = xsections[dataset]
     isData = (xs == -1)
     # entries[key] = {'files': [...], 'nevents': N}; one key per dataset (simulation)
     # or per primary dataset and era (data)
     entries = {}
     if options.custom:
          redirect = eos
          urllist = []
          for folder in custom[options.year]:
               path=folder+'/'+dataset
               urllist += find([path])
          for url in urllist[:].copy():
               print(url)
               if options.year not in url:
                    urllist.remove(url)
                    continue
               if 'Data' in url and 'KITv2' in url:
                    urllist.remove(url)
                    continue
               if 'failed' in url: 
                    urllist.remove(url)
                    continue
               if '.root' not in url: 
                    urllist.remove(url)
                    continue
               if options.skip and url.split('store')[-1] in skip:
                    urllist.remove(url)
                    print(url,'found in',options.skip)
                    continue
               if options.remove:
                    try:
                        infile = uproot.open(redirect+url)
                    except:
                        print("File",redirect+url,"is corrupted, removing.")
                        urllist.remove(url)
                        removed.append(url)
                        continue
                    else:
                        del infile
          # The number of events is not known from DAS for custom samples
          entries[dataset] = {'files': [redirect+url for url in urllist if '/' in url], 'nevents': -1}

     else:
          redirect = xcache
          for campaign in campaigns[options.year]['Data' if isData else 'MC']:
              # Data: the primary dataset is split in several ones (JetMET0, JetMET1, ...)
              query=dasgoclient+" --query=\"dataset dataset=/"+dataset+("*" if isData else "")+"/"+campaign+"*/NANOAOD*\""
              pds=os.popen(query).read()
              if 'ERROR' in pds:
                   print('Error in query for',dataset,campaign)
                   continue
              if not pds: 
                   print('Empty query for',dataset,campaign)
                   continue
              print('Correct query:',query)
              print('Primary datasets are:',pds.split("\n"))
              for pd in pds.split("\n"):
                   if '/' not in pd: continue
                   print("Considering dataset",pd)
                   if options.transfer:
                     query=dasgoclient+" --query=\"site dataset="+pd+"\""
                     sites=os.popen(query).read()
                     print("Check if",options.transfer,"is in", sites.split("\n"))
                     if options.transfer not in sites.split("\n"):
                       print(options.transfer,"not in", sites.split("\n"))
                       print("Initiating transfer")
                       os.system('rucio add-rule cms:'+pd+' 1 '+options.transfer+' '+\
                       '--lifetime 15780000 '+\
                       '--comment \'example\' '+\
                       '--grouping \'ALL\' '+\
                       '--ask-approval '+\
                       '--activity \'User AutoApprove\'')
                   # Simulation: /<dataset>/<campaign>-<conditions>-<version>/NANOAODSIM -> <dataset>
                   # Data:       /JetMET0/Run2024C-<processing>-<version>/NANOAOD        -> JetMET0_Run2024C
                   key = dataset
                   if isData:
                        key = pd.split('/')[1]+'_'+pd.split('/')[2].split('-')[0]
                   if key in entries:
                        print('WARNING:',pd,'is added to',key,'which already has files from another DAS dataset. Check that they are not the same events.')
                   else:
                        entries[key] = {'files': [], 'nevents': 0}
                   # Files and number of events of each file
                   query=dasgoclient+" --query=\"file dataset="+pd+"\" -json"
                   for record in json.loads(os.popen(query).read()):
                        for _file in record.get('file', []):
                             if '/' not in _file.get('name', ''): continue
                             entries[key]['files'].append(redirect+_file['name'])
                             entries[key]['nevents'] += int(_file['nevents'])
     for key, entry in entries.items():
          print(key,'files:',len(entry['files']),'events:',entry['nevents'])
          if entry['files']:
              datadef[key] = {
                  'files': entry['files'],
                  'xs': xs,
                  'nevents': entry['nevents'],
              }
        
os.makedirs("metadata", exist_ok=True)
json_output = "metadata/"+options.metadata+".json.gz"
with gzip.open(json_output, "wt") as fout:
     json.dump(datadef, fout, indent=4)
     #fp.write("\n")

if options.remove:
     lists = "data/removed_files.txt"
     with open(lists, "w") as fout:
          fout.writelines(removed)
