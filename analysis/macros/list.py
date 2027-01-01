#!/usr/bin/env python
###
# Creates metadata/<name>.json.gz: for each dataset, the list of its files, its cross section and
# its number of events. To be run from the analysis folder, after sourcing env.sh (grid proxy for the
# dataset catalogue, and PYTHONPATH to find data/process.py):
#   python macros/list.py -y 2024 -m 2024
# An existing file can be edited, giving comma-separated strings looked for in the dataset names:
#   python macros/list.py -y 2024 -m 2024 -u TBbarto,TbarBto    adds the matching datasets of data/process.py
#   python macros/list.py -y 2024 -m 2024 -e HT-40to70          erases the matching entries of the file
# -v leaves out the matching datasets of data/process.py, when a file is created or updated.
# One entry per dataset:
#   simulation: the dataset name of data/process.py, e.g. TTto4Q_TuneCP5_13p6TeV_powheg-pythia8
#   data:       primary dataset and era, e.g. JetMET0_Run2024C
# The files are read from the site given with -t (default T2_CH_CERN). A dataset that is not entirely
# at that site is requested there with a Rucio rule, as soon as this script is run.
# Datasets and files come from the CMS dataset catalogue (DBS), queried directly with the grid proxy:
# the DAS client (dasgoclient) does not work at coffea-casa.
###
import os
import sys
import urllib.parse
import uproot
from data.process import *
from optparse import OptionParser
import json
import gzip

parser = OptionParser()
parser.add_option('-y', '--year', help='year (2024)', dest='year')
parser.add_option('-d', '--dataset', help='only the processes of data/process.py whose name contains one of these comma-separated strings', dest='dataset')
parser.add_option('-m', '--metadata', help='name of the output: metadata/<name>.json.gz', dest='metadata')
parser.add_option('-u', '--update', help='add to the existing metadata/<name>.json.gz the datasets of data/process.py whose name contains one of these comma-separated strings; the entries already in the file are kept as they are', dest='update')
parser.add_option('-e', '--erase', help='erase from the existing metadata/<name>.json.gz the entries whose name contains one of these comma-separated strings, and stop', dest='erase')
parser.add_option('-v', '--exclude', help='leave out the datasets of data/process.py whose name contains one of these comma-separated strings', dest='exclude')
parser.add_option('-c', '--custom', action='store_true', dest='custom', help='custom samples, listed from the folders in this script instead of the dataset catalogue')
parser.add_option('-k', '--skip', help='with --custom: text file with files to leave out, one per line', dest='skip')
parser.add_option('-r', '--remove', action='store_true', dest='remove', help='with --custom: open every file and leave out the ones that cannot be opened; they are listed in data/removed_files.txt')
parser.add_option('-t', '--transfer', help='site the files are read from: T2_CH_CERN (default), T2_US_Nebraska (coffea-casa), T2_US_Purdue or T1_US_FNAL_Disk (LPC). Datasets that are not entirely at that site are requested there with a Rucio rule', dest='transfer', default='T2_CH_CERN')
(options, args) = parser.parse_args()
if not options.year or not options.metadata:
     parser.error('year (-y) and metadata (-m) are required, e.g. -y 2024 -m 2024')


# Patterns of the processed dataset name, /<primary dataset>/<pattern>*/NANOAOD*
# 2024, NanoAODv15. Checked against DBS on 2026-12-24 for JetMET and the ttbar samples.
# Simulation: the conditions are part of the pattern, to leave out the special productions of the same
# campaign (BTVNanoV15, JMENanoV15, fast simulation); extensions (_ext1, ...) are included.
campaigns = {}
campaigns['2024'] = {
    'MC':   ['RunIII2024Summer24NanoAODv15-150X_mcRun3_2024_realistic_v2'],
    'Data': ['Run2024*MINIv6NANOv15'],
}

# Prefix of the file paths for each site the files can be read from (option -t)
globalredirect = {}
globalredirect['T2_CH_CERN'] = "root://eoscms.cern.ch:1094/"
globalredirect['T2_US_Nebraska'] = "root://xcache/" # through the XCache of coffea-casa
globalredirect['T2_US_Purdue'] = "root://eos.cms.rcac.purdue.edu/"
globalredirect['T1_US_FNAL_Disk'] = "root://cmsxrootd-site.fnal.gov/" # Fermilab, for the LPC

# Dataset catalogue (DBS), queried with the grid proxy
dbsurl = 'https://cmsweb.cern.ch/dbs/prod/global/DBSReader'
proxy = os.environ.get('X509_USER_PROXY', '/tmp/x509up_u'+str(os.getuid()))
# Certification authorities from CVMFS: the ones of the coffea-casa image do not include the current
# CERN ones. Not taken from X509_CERT_DIR, which has to keep its value for XCache to work.
capath = '/cvmfs/grid.cern.ch/etc/grid-security/certificates'

def dbs(api, **parameters):
  # Returns the list of records of a DBS query, e.g. dbs('files', dataset=..., detail=1)
  url = dbsurl+'/'+api+'?'+urllib.parse.urlencode(parameters, safe='/*')
  result = os.popen("curl -s --cert "+proxy+" --key "+proxy+" --capath "+capath+" '"+url+"'").read()
  try:
    records = json.loads(result)
  except ValueError:
    sys.exit('DBS query failed (is the grid proxy valid?): '+url+'\n'+result[:500])
  if not isinstance(records, list) or any('error' in record for record in records):
    sys.exit('DBS query failed: '+url+'\n'+result[:500])
  return records

# Rucio, for the transfers. The client comes from coffea and uses the grid proxy.
rucio = None
def transfer(pd, site):
  # Requests a copy of the dataset at the site, unless all its files are there already
  global rucio
  if rucio is None:
    from coffea.dataset_tools import rucio_utils
    rucio = rucio_utils.get_rucio_client()
  # A dataset is made of blocks of files: it is at the site if every block has a complete replica there
  blocks = [block['name'] for block in rucio.list_content('cms', pd)]
  missing = []
  for block in blocks:
    complete = False
    for replica in rucio.list_dataset_replicas('cms', block):
      if replica['rse'] == site and replica['available_length'] == replica['length']:
        complete = True
    if not complete:
      missing.append(block)
  print("Check if",pd,"is at",site+":",len(blocks)-len(missing),"of",len(blocks),"blocks are there")
  if not missing:
    return
  # Already requested, and not yet complete
  rules = [rule for rule in rucio.list_did_rules('cms', pd) if rule['rse_expression'] == site]
  if rules:
    print("Rule(s) for",site,"already there, state:",[rule['state'] for rule in rules])
    return
  print("Initiating transfer")
  rucio.add_replication_rule(
    dids=[{'scope': 'cms', 'name': pd}],
    copies=1,
    rse_expression=site,
    lifetime=15780000,
    comment='example',
    grouping='ALL',
    ask_approval=True,
    activity='User AutoApprove',
  )

# Custom samples (--custom): storage element and folders where they are looked for, as <folder>/<dataset>.
# 2024: the private mono-W' signal production, in the lpcmetx group area at the LPC. Each mass point has
# files in two folders: the jobs run with HTCondor at the LPC and the ones run with CRAB.
# The points (200, 10), (200, 100) and (300, 10) were generated again with the s-channel W' only, in a third
# folder: their files in the first two folders are left out with --skip.
eos = "root://cmseos.fnal.gov/"
custom = {}
custom['2024'] = [
    '/store/user/lpcmetx/MonoWprime/2024',
    '/store/user/lpcmetx/MonoWprime/2024_crab',
    '/store/user/lpcmetx/MonoWprime/2024_schannel_crab',
]

if options.year not in campaigns:
     sys.exit('Year '+options.year+' not available: '+', '.join(campaigns))
if options.transfer not in globalredirect:
     sys.exit('Site '+options.transfer+' not available: '+', '.join(globalredirect))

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
     if not os.path.isfile(options.skip):
          sys.exit('File '+options.skip+' does not exist')
          
     skip = []
     corrupted = open(options.skip, 'r')
     for rootfile in corrupted.readlines():
          skip.append(rootfile.strip().split('store')[1])

removed = []
datadef = {}
datasets = []
json_output = "metadata/"+options.metadata+".json.gz"
if options.update or options.erase:
     # Start from the existing file: its entries are kept as they are
     if not os.path.isfile(json_output):
          sys.exit('File '+json_output+' does not exist: nothing to edit')
     with gzip.open(json_output) as fin:
          datadef = json.load(fin)
     print('Editing',json_output,'which has',len(datadef),'entries')
if options.erase:
     for key in list(datadef.keys()):
          if any(_dataset in key for _dataset in options.erase.split(',')):
               print('Erasing',key)
               del datadef[key]
     with gzip.open(json_output, "wt") as fout:
          json.dump(datadef, fout, indent=4)
     print(json_output,'now has',len(datadef),'entries')
     sys.exit(0)
for dataset in xsections.keys():
     if options.dataset:
          if not any(_dataset in dataset for _dataset in options.dataset.split(',')): continue
     if options.exclude:
          if any(_dataset in dataset for _dataset in options.exclude.split(',')): continue
     if options.update:
          if not any(_dataset in dataset for _dataset in options.update.split(',')): continue
          # Already in the file: simulation has an entry with the name of the dataset,
          # data has entries starting with it (e.g. JetMET0_Run2024C for JetMET)
          if dataset in datadef or (xsections[dataset] == -1 and any(key.startswith(dataset) for key in datadef)):
               print(dataset,'is already in',json_output+': kept as it is')
               continue
     xs = xsections[dataset]
     isData = (xs == -1)
     # entries[key] = {'files': [...], 'nevents': N}; one key per dataset (simulation)
     # or per primary dataset and era (data)
     entries = {}
     if options.custom:
          redirect = eos
          urllist = []
          for folder in custom[options.year]:
               # The folder of a signal sample has the name of the dataset without the underscore
               # that ends it in data/process.py
               path=folder+'/'+dataset.rstrip('_')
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
          redirect = globalredirect[options.transfer]
          for campaign in campaigns[options.year]['Data' if isData else 'MC']:
              # Data: the primary dataset is split in several ones (JetMET0, JetMET1, ...)
              pattern="/"+dataset+("*" if isData else "")+"/"+campaign+"*/NANOAOD*"
              pds=[record['dataset'] for record in dbs('datasets', dataset=pattern)]
              if not pds: 
                   print('Empty query for',pattern)
                   continue
              print('Correct query:',pattern)
              print('Primary datasets are:',pds)
              for pd in pds:
                   print("Considering dataset",pd)
                   transfer(pd, options.transfer)
                   # Simulation: /<dataset>/<campaign>-<conditions>-<version>/NANOAODSIM -> <dataset>
                   # Data:       /JetMET0/Run2024C-<processing>-<version>/NANOAOD        -> JetMET0_Run2024C
                   key = dataset
                   if isData:
                        key = pd.split('/')[1]+'_'+pd.split('/')[2].split('-')[0]
                   if key in entries:
                        print('WARNING:',pd,'is added to',key,'which already has files from another dataset. Check that they are not the same events.')
                   else:
                        entries[key] = {'files': [], 'nevents': 0}
                   # Files and number of events of each file
                   for _file in dbs('files', dataset=pd, detail=1):
                        if not _file['is_file_valid']: continue
                        entries[key]['files'].append(redirect+_file['logical_file_name'])
                        entries[key]['nevents'] += int(_file['event_count'])
     for key, entry in entries.items():
          print(key,'files:',len(entry['files']),'events:',entry['nevents'])
          if entry['files']:
              datadef[key] = {
                  'files': entry['files'],
                  'xs': xs,
                  'nevents': entry['nevents'],
              }
        
os.makedirs("metadata", exist_ok=True)
with gzip.open(json_output, "wt") as fout:
     json.dump(datadef, fout, indent=4)
     #fp.write("\n")

if options.remove:
     lists = "data/removed_files.txt"
     with open(lists, "w") as fout:
          fout.writelines(url+'\n' for url in removed)
