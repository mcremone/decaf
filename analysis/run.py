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
    else:
        executor = processor.FuturesExecutor(workers=options.workers)
    cachestrategy = None
    if options.cache:
        # coffea asks for a new cache object for every chunk. The workers of the Dask cluster do
        # not have this repository, so the object is pickled together with its class, and every
        # chunk unpickles its own copy.
        cloudpickle.register_pickle_by_value(libs.columncache)
        cachestrategy = partial(cloudpickle.loads, cloudpickle.dumps(ColumnCache(options.cache)))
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
    parser.add_option('-d', '--dataset', help='dataset', dest='dataset')
    parser.add_option('-e', '--executor', help="'futures' (default, local processes), 'dask' (the cluster of coffea-casa) or 'gateway' (Dask Gateway, Purdue AF)", dest='executor', default='futures')
    parser.add_option('-n', '--cores', help="With 'gateway', when the cluster is created here: cores of each worker (default 8; Purdue AF allows up to 64)", dest='cores', type=int, default=8)
    parser.add_option('-g', '--memory', help="With 'gateway', when the cluster is created here: memory of each worker in GiB (default 32, i.e. 4 per core; Purdue AF allows up to 64)", dest='memory', type=float, default=32)
    parser.add_option('-s', '--scheduler', help='Address of the Dask scheduler', dest='scheduler', default='tls://localhost:8786')
    parser.add_option('-w', '--workers', help="Number of local processes ('futures'), or of workers of the cluster created here ('gateway')", dest='workers', type=int, default=8)
    parser.add_option('-c', '--chunksize', help='Number of events processed at a time (default 100000)', dest='chunksize', type=int, default=100000)
    parser.add_option('-x', '--maxchunks', help='For tests: stop after this number of chunks of each dataset (default: all)', dest='maxchunks', type=int, default=None)
    parser.add_option('-k', '--cache', help='Folder, visible to all workers, where the columns read from the input files are kept with fast compression and reused (default: no cache). Only found again with the same chunk size.', dest='cache', default=None)
    (options, args) = parser.parse_args()
    
    processor_instance=load('data/'+options.processor+'.processor')
    with gzip.open("metadata/"+options.metadata+".json.gz") as fin:
        samplefiles = json.load(fin)
    run(processor_instance, samplefiles)
