#!/usr/bin/env python
import pickle
import json
import time
import gzip
import os
from functools import partial
from optparse import OptionParser

import uproot
#uproot.open.defaults["xrootd_handler"] = uproot.MultithreadedXRootDSource

import cloudpickle
import numpy as np
from coffea import processor
from coffea.nanoevents import NanoAODSchema
from coffea.util import load, save
import libs.columncache
from libs.columncache import ColumnCache

import warnings
warnings.filterwarnings("ignore")

def run(processor_instance, samplefiles):
    fileslice = slice(None)
    if options.executor == 'dask':
        from dask.distributed import Client
        executor = processor.DaskExecutor(client=Client(options.scheduler))
    elif options.executor == 'gateway':
        # Dask Gateway (Purdue AF). A user can have one cluster: if it exists it is used as it is,
        # otherwise it is created here, with the software environment of this repository (pixi.toml)
        # and the environment variables of this session (grid proxy, PYTHONPATH), and it is shut
        # down when this script ends.
        from dask_gateway import Gateway
        gateway = Gateway()
        clusters = gateway.list_clusters()
        if clusters:
            cluster = gateway.connect(clusters[0].name)
        else:
            cluster = gateway.new_cluster(pixi_project=os.path.dirname(os.getcwd()),
                                          worker_cores=options.cores,
                                          worker_memory=options.memory,
                                          env=dict(os.environ))
            cluster.scale(options.workers)
        executor = processor.DaskExecutor(client=cluster.get_client())
    elif options.executor == 'lxplus':
        # HTCondor at CERN, through dask_lxplus. The scheduler runs here, on the lxplus node: this
        # script must stay alive until the end (use tmux). The workers run the same LCG release
        # sourced in env.sh, from CVMFS, with the environment variables of this session (grid proxy,
        # PYTHONPATH), and send their logs to logs/dask. Jobs are submitted spooled, so this works
        # from EOS.
        import socket
        from dask.distributed import Client
        from dask_lxplus import CernCluster
        cluster = CernCluster(cores=options.cores,
                              processes=options.processes,
                              memory=str(options.memory*options.processes)+'GiB',
                              disk='2GB',
                              death_timeout='3600',
                              lcg=True,
                              nanny=False,
                              container_runtime='none',
                              log_directory=os.getcwd()+'/logs/dask',
                              scheduler_options={'port': options.port, 'host': socket.gethostname()},
                              job_extra={'MY.JobFlavour': '"'+options.flavour+'"'})
        cluster.scale(options.workers)
        executor = processor.DaskExecutor(client=Client(cluster))
    elif options.executor == 'lpc':
        # HTCondor at the LPC, through lpcjobqueue. This script runs inside the coffea container opened
        # with ./shell, and must stay alive until the end (use tmux). The workers run the same container,
        # with the Python environment of the decaf folder (.env), which is shipped to them. They see no
        # disk of the login node: the input files and the column cache are reached through xrootd, with
        # the grid proxy of the home folder. They receive the settings of env.sh, and send their logs
        # to a folder of the LPC scratch area, where files live three days.
        from dask.distributed import Client
        from lpcjobqueue import LPCCondorCluster
        limits = ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'MALLOC_TRIM_THRESHOLD_', 'DASK_DISTRIBUTED__COMM__TIMEOUTS__CONNECT']
        cluster = LPCCondorCluster(cores=options.cores,
                                   processes=options.processes,
                                   memory=str(options.memory*options.processes)+'GiB',
                                   disk='2GB',
                                   death_timeout='3600',
                                   ship_env=True,
                                   log_directory='/uscmst1b_scratch/lpc1/3DayLifetime/'+os.environ['USER']+'/decaf_logs',
                                   job_script_prologue=['export '+limit+'='+os.environ[limit] for limit in limits if limit in os.environ])
        cluster.scale(options.workers)
        executor = processor.DaskExecutor(client=Client(cluster))
    else:
        executor = processor.FuturesExecutor(workers=options.workers)
    # Column cache (used by default, unless --nocache): the columns read from the input files are
    # kept, with fast compression, in <cache folder>/<name> and reused by the runs that follow,
    # together with the preselection of the processor and its sums of generator weights.
    # The cache folder is analysis/cache unless given with --cachefolder. <name> is the name of the
    # processor without the prefix of its mode (as the folder in hists/ of analysis mode, e.g.
    # monowprime2024): the two modes share one cache. It is only found again with the same
    # chunk size.
    cachestrategy = None
    if options.cache:
        # An xrootd address (root://<server>//<folder>) is used as it is
        cache = options.cachefolder+'/'+options.processor.removeprefix('btag_')
        if not options.cachefolder.startswith('root://'):
            cache = os.path.abspath(cache)
        # coffea asks for a new cache object for every chunk. The workers of the Dask cluster do
        # not have this repository, so the object is pickled together with its class, and every
        # chunk unpickles its own copy.
        cloudpickle.register_pickle_by_value(libs.columncache)
        cachestrategy = partial(cloudpickle.loads, cloudpickle.dumps(ColumnCache(cache)))
    runner = processor.Runner(executor=executor,
                              schema=NanoAODSchema,
                              skipbadfiles=True,
                              chunksize=options.chunksize,
                              maxchunks=options.maxchunks,
                              cachestrategy=cachestrategy,
                              )
    for dataset, info in samplefiles.items():
        filelist = {}
        if options.dataset:
            if not any(_dataset in dataset for _dataset in options.dataset.split(',')): continue
        if options.exclude:
            if any(_dataset in dataset for _dataset in options.exclude.split(',')): continue
        print('Processing:',dataset)
        files = []
        for file in info['files'][fileslice]:
            files.append(file)
        filelist[dataset] = files
    
        tstart = time.time()
        output = runner(filelist,
                        treename='Events',
                        processor_instance=processor_instance,
                        )

        os.system("mkdir -p hists/"+options.processor)
        save(output,'hists/'+options.processor+'/'+dataset+'.coffea')        
        dt = time.time() - tstart
        nworkers = options.workers
        print("%.2f us*cpu overall" % (1e6*dt*nworkers, ))

if __name__ == '__main__':
    parser = OptionParser()
    parser.add_option('-p', '--processor', help='processor', dest='processor')
    parser.add_option('-m', '--metadata', help='metadata', dest='metadata')
    parser.add_option('-d', '--dataset', help='only the datasets whose name contains one of these comma-separated strings', dest='dataset')
    parser.add_option('-v', '--exclude', help='leave out the datasets whose name contains one of these comma-separated strings', dest='exclude')
    parser.add_option('-e', '--executor', help="'futures' (default, local processes), 'dask' (the cluster of coffea-casa), 'gateway' (Dask Gateway, Purdue AF), 'lxplus' (HTCondor at CERN) or 'lpc' (HTCondor at the LPC)", dest='executor', default='futures')
    parser.add_option('-n', '--cores', help="With 'gateway', 'lxplus' and 'lpc', when the cluster is created here: cores of each worker, or of each job with -j (default 1: workers with more than one core were measured 3 to 4 times slower for the same total)", dest='cores', type=int, default=1)
    parser.add_option('-j', '--processes', help="With 'lxplus' and 'lpc': number of workers started inside each job (default 1). Each takes one chunk at a time, in its own process, and the cores of the job (-n) are shared among them: -n 8 -j 8 gives eight single-core workers per job, -n 8 -j 1 one worker with eight threads (slow: see env.sh). -w counts jobs, so the workers are -w times -j, and the memory (-g) is for each worker", dest='processes', type=int, default=1)
    parser.add_option('-g', '--memory', help="With 'gateway', 'lxplus' and 'lpc', when the cluster is created here: memory of each worker in GiB (default 3; at CERN a job asking for more is charged, and given, one more core every 3 GiB)", dest='memory', type=float, default=3)
    parser.add_option('-f', '--flavour', help="With 'lxplus': HTCondor job flavour, i.e. the longest life of a worker (espresso 20 min, microcentury 1 h, longlunch 2 h, workday 8 h, tomorrow 1 d; default workday)", dest='flavour', default='workday')
    parser.add_option('-o', '--port', help="With 'lxplus': port of the Dask scheduler on this node (default 8786; choose another one if it is taken)", dest='port', type=int, default=8786)
    parser.add_option('-s', '--scheduler', help='Address of the Dask scheduler', dest='scheduler', default='tls://localhost:8786')
    parser.add_option('-w', '--workers', help="Number of local processes ('futures'), or of workers of the cluster created here ('gateway', 'lxplus', 'lpc'); with -j, number of jobs", dest='workers', type=int, default=8)
    parser.add_option('-c', '--chunksize', help='Number of events processed at a time (default 100000)', dest='chunksize', type=int, default=100000)
    parser.add_option('-x', '--maxchunks', help='For tests: stop after this number of chunks of each dataset (default: all)', dest='maxchunks', type=int, default=None)
    parser.add_option('-k', '--nocache', help="Do not use the column cache (it is used by default)", action='store_false', dest='cache', default=True)
    parser.add_option('-a', '--cachefolder', help="Folder of the column caches, visible to all workers (default: cache, i.e. analysis/cache), or an xrootd address, e.g. root://cmseos.fnal.gov//store/user/<user>/cache; the cache of a processor is its subfolder with the processor name, e.g. cache/monowprime2024", dest='cachefolder', default='cache')
    (options, args) = parser.parse_args()
    
    processor_instance=load('data/'+options.processor+'.processor')
    with gzip.open("metadata/"+options.metadata+".json.gz") as fin:
        samplefiles = json.load(fin)
    run(processor_instance, samplefiles)
