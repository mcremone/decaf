import glob
import io
import os
import tarfile
import uuid
from collections.abc import MutableMapping

import numpy as np
import zstandard


class ColumnCache(MutableMapping):
    """
    Persistent cache of the columns read from the input files.

    NanoAOD files are compressed with LZMA, which is slow to unpack. Every column that coffea
    reads (one branch, for the events of one chunk) is saved here with fast compression (zstd),
    and the next time the same column of the same chunk is needed it is taken from here instead
    of the NanoAOD file.

    The cache holds all events of a chunk and knows nothing about the analysis: it can be deleted
    at any time, entirely or in part, and the results stay the same.

    coffea identifies a column with a key:

        <unique ID of the input file>/<tree>/<first event>-<last event>/<attribute>/<branch and how to read it>

    so the cache is only found again if the chunk size is the same.

    Layout on disk:

        <folder>/<first two characters of the file ID>/<file ID>/<first event>-<last event>.<random name>.tar

    Each tar file holds one entry per column: the key is the name, the content is the array in
    numpy format compressed with zstd. Every process writes its own tar file, so no two processes
    write to the same file. Columns touched for the first time in a later run go to a new tar file
    next to the existing ones.

    coffea creates one object of this class for every chunk.
    """

    def __init__(self, folder):
        self.folder = folder
        self.in_memory = {}   # key -> array, for the columns already used in this chunk
        self.on_disk = {}     # key -> (tar file, position of the column in it, size)
        self.listed = set()   # chunks whose tar files have already been listed
        self.readers = {}     # tar file -> open file, for reading
        self.writers = {}     # chunk -> open tar file, for the columns added by this object

    def chunk_files(self, key):
        file_id, tree, entry_range = key.split('/')[:3]
        return os.path.join(self.folder, file_id[:2], file_id, entry_range)

    def list_chunk(self, key):
        chunk = self.chunk_files(key)
        if chunk in self.listed:
            return
        self.listed.add(chunk)
        for path in glob.glob(glob.escape(chunk) + '.*.tar'):
            size_on_disk = os.path.getsize(path)
            try:
                with tarfile.open(path) as tar:
                    for column in tar:
                        # A file that is still being written, or that was cut short, can end with
                        # an incomplete column.
                        if column.offset_data + column.size > size_on_disk:
                            break
                        self.on_disk[column.name] = (path, column.offset_data, column.size)
            except tarfile.ReadError:
                continue

    def __contains__(self, key):
        self.list_chunk(key)
        return key in self.in_memory or key in self.on_disk

    def __getitem__(self, key):
        self.list_chunk(key)
        if key in self.in_memory:
            return self.in_memory[key]
        path, position, size = self.on_disk[key]
        if path not in self.readers:
            self.readers[path] = open(path, 'rb')
        self.readers[path].seek(position)
        compressed = self.readers[path].read(size)
        array = np.load(io.BytesIO(zstandard.ZstdDecompressor().decompress(compressed)), allow_pickle=False)
        self.in_memory[key] = array
        return array

    def __setitem__(self, key, array):
        self.in_memory[key] = array
        if array.dtype == object:
            return
        chunk = self.chunk_files(key)
        if chunk not in self.writers:
            os.makedirs(os.path.dirname(chunk), exist_ok=True)
            self.writers[chunk] = tarfile.open(chunk + '.' + uuid.uuid4().hex + '.tar', 'w')
        uncompressed = io.BytesIO()
        np.save(uncompressed, array, allow_pickle=False)
        compressed = zstandard.ZstdCompressor(level=3).compress(uncompressed.getvalue())
        column = tarfile.TarInfo(name=key)
        column.size = len(compressed)
        self.writers[chunk].addfile(column, io.BytesIO(compressed))
        self.writers[chunk].fileobj.flush()

    def __delitem__(self, key):
        del self.in_memory[key]

    def __iter__(self):
        return iter(set(self.in_memory) | set(self.on_disk))

    def __len__(self):
        return len(set(self.in_memory) | set(self.on_disk))
