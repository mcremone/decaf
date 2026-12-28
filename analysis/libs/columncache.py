import glob
import io
import os
import tarfile
import time
import uuid
from collections.abc import MutableMapping
from urllib.parse import quote, unquote

import numpy as np
import zstandard
from XRootD import client
from XRootD.client.flags import OpenFlags


def server_and_path(address):
    # 'root://cmseos.fnal.gov//store/user/x' -> ('root://cmseos.fnal.gov', '/store/user/x')
    server, slash, path = address[len('root://'):].partition('/')
    return 'root://' + server, path


class ColumnCache(MutableMapping):
    """
    Persistent cache of the columns read from the input files.

    NanoAOD files are compressed with LZMA, which is slow to unpack. Every column that coffea
    reads (one branch, for the events of one chunk) is saved here with fast compression (zstd),
    and the next time the same column of the same chunk is needed it is taken from here instead
    of the NanoAOD file.

    coffea creates one object of this class for every chunk, and identifies a column with a key:

        <unique ID of the input file>/<tree>/<first event>-<last event>/<attribute>/<branch and how to read it>

    so the cache is only found again if the chunk size is the same. The first three parts name the
    chunk.

    Events used by the processor
    ----------------------------
    The processor reads what it needs for its preselection, then calls `select(selected, sums)`:
    one boolean per event of the chunk, and a dictionary of numbers computed from all the events
    (the sums of generator weights). From then on it promises to use only the selected events.

    Nothing is saved before that call. At the call, the selection and the sums are saved, together
    with the columns read up to then; these, and every column read afterwards, are saved with the
    values of all other events set to zero, which compresses to almost nothing. The arrays keep
    their full length, so they stay aligned with every other column.

    In the runs that follow, `preselection(chunk)` gives the selection and the sums back, so that the
    processor does not compute them again and no column is read for all the events.

    A column is given back only after `select` has been called, and only if every event selected
    now was also selected when the column was saved. Otherwise it is read again from the NanoAOD
    file.

    Layout on disk
    --------------
        <folder>/<first two characters of the file ID>/<file ID>/<first event>-<last event>.<random name>.tar

    Each tar file holds one entry per column: the key is the name, the content is the array in
    numpy format compressed with zstd. Every process writes its own tar file, so no two processes
    write to the same file. Columns touched for the first time in a later run go to a new tar file
    next to the existing ones. Any of these files can be deleted at any time, and all of them must
    be when the preselection of the processor changes.

    If a tar file cannot be written, the chunk is processed all the same and is simply not saved.

    Cache on another storage, through xrootd
    ----------------------------------------
    The folder can be an xrootd address, e.g. root://cmseos.fnal.gov//store/user/<user>/cache: the
    layout is the same. A storage reached through the network is slow to answer, so it is asked as
    few times as possible: the tar files of a chunk are listed once and each is read whole, in one
    go; the columns added by this object are collected in memory and sent as one new tar file when
    the processor calls `send()`, at the end of the chunk.
    A tar file that cannot be read is ignored (its columns are read from the NanoAOD file), and one
    that cannot be sent after three attempts is lost for the cache only.
    """

    def __init__(self, folder):
        self.folder = folder
        self.remote = folder.startswith('root://')   # the folder is reached through xrootd
        self.downloaded = {}   # tar file -> its whole content, for the tar files read through xrootd
        self.to_send = {}      # chunk -> content of the tar file to send through xrootd for the columns added by this object
        self.selected = None   # one boolean per event of the chunk, once the processor has called select
        self.in_memory = {}    # key -> array, for the columns already used in this chunk
        self.before_selection = {}   # key -> array, for the columns read before select was called
        self.whole = {}        # key -> (tar file, position, size) of a column saved with all its events
        self.blanked = {}      # key -> list of (tar file, position, size) of a column saved with only the selected events
        self.selections = {}   # tar file -> (tar file, position, size) of the selection its blanked columns were saved with
        self.sums = {}         # tar file -> (where its names are, where its values are), for the sums saved with the selection
        self.covers = {}       # tar file -> True if its selection contains every event selected now
        self.listed = set()    # chunks whose tar files have already been listed
        self.readers = {}      # tar file -> open file, for reading
        self.writers = {}      # chunk -> open tar file, for the columns added by this object
        self.selection_saved = set()   # chunks whose tar file already holds the selection
        self.not_saved = set()   # chunks that could not be written: their columns are not saved in this run

    def __deepcopy__(self, memo):
        # ak.copy copies an array together with everything coffea attaches to it, this cache included.
        # The copied array keeps using this same cache (its open files cannot be copied).
        return self

    def preselection(self, chunk):
        # The selection and the sums an earlier run saved for this chunk, or None.
        # chunk: <unique ID of the input file>/<tree>/<first event>-<last event>
        self.list_chunk(chunk)
        for path in self.sums:
            # A file cut short while it was written can lack one of the three
            if None in self.sums[path] or path not in self.selections:
                continue
            names = self.read(*self.sums[path][0])
            values = self.read(*self.sums[path][1])
            sums = {str(name): float(value) for name, value in zip(names, values)}
            return self.read(*self.selections[path]), sums
        return None

    def select(self, selected, sums={}):
        assert self.selected is None, 'The events used by the processor can be declared only once per chunk'
        self.selected = np.asarray(selected, dtype=bool)
        if not self.before_selection:
            return
        # First run on this chunk: the selection and the sums are saved, then the columns read so far
        chunk = '/'.join(next(iter(self.before_selection)).split('/')[:3])
        if self.preselection(chunk) is None:
            files = self.chunk_files(chunk)
            self.write(files, chunk + '/selection', self.selected)
            self.write(files, chunk + '/sums/names', np.array(list(sums.keys()), dtype=str))
            self.write(files, chunk + '/sums/values', np.array(list(sums.values()), dtype=np.float64))
            self.selection_saved.add(files)
        for key, array in self.before_selection.items():
            if key in self.whole or self.find_blanked(key) is not None:
                continue
            self.save(key, array)
        self.before_selection = {}
        # No event selected: the processor stops here, and nothing else is read for this chunk
        if not self.selected.any():
            self.send()

    def chunk_files(self, key):
        file_id, tree, entry_range = key.split('/')[:3]
        return os.path.join(self.folder, file_id[:2], file_id, entry_range)

    def tar_files(self, chunk):
        # The tar files saved so far for one chunk.
        if not self.remote:
            return glob.glob(glob.escape(chunk) + '.*.tar')
        server, folder = server_and_path(os.path.dirname(chunk))
        status, listing = client.FileSystem(server).dirlist(folder, timeout=60)
        if not status.ok:
            # Nothing has been saved yet for this input file (the folder is not there), or the
            # storage does not answer: in both cases the columns are read from the NanoAOD file.
            return []
        name = os.path.basename(chunk)
        return [os.path.dirname(chunk) + '/' + entry.name for entry in listing if entry.name.startswith(name + '.') and entry.name.endswith('.tar')]

    def download(self, path):
        # The whole content of a tar file read through xrootd, or None if it cannot be read.
        with client.File() as file:
            status, nothing = file.open(path, OpenFlags.READ, timeout=60)
            if status.ok:
                status, content = file.read(timeout=600)
        if not status.ok:
            print('Column cache: cannot read', path, '(' + status.message.strip() + '). Its columns are read from the input file.', flush=True)
            return None
        return content

    def saved_columns(self, path):
        # The columns saved in one tar file: (name, where it is in the file).
        saved = []
        if self.remote:
            content = self.download(path)
            if content is None:
                return saved
            self.downloaded[path] = content
            size_on_disk = len(content)
            opened = dict(fileobj=io.BytesIO(content))
        else:
            size_on_disk = os.path.getsize(path)
            opened = dict(name=path)
        try:
            with tarfile.open(**opened) as tar:
                for column in tar:
                    # A file that is still being written, or that was cut short, can end with
                    # an incomplete column.
                    if column.offset_data + column.size > size_on_disk:
                        break
                    saved.append((column.name, (path, column.offset_data, column.size)))
        except tarfile.ReadError:
            pass
        return saved

    def list_chunk(self, key):
        chunk = self.chunk_files(key)
        if chunk in self.listed:
            return
        self.listed.add(chunk)
        for path in self.tar_files(chunk):
            for name, where in self.saved_columns(path):
                if name.endswith('/selection'):
                    self.selections[path] = where
                elif name.endswith('/sums/names'):
                    self.sums.setdefault(path, [None, None])[0] = where
                elif name.endswith('/sums/values'):
                    self.sums.setdefault(path, [None, None])[1] = where
                elif name.endswith('/selected-events-only'):
                    self.blanked.setdefault(name[:-len('/selected-events-only')], []).append(where)
                else:
                    self.whole[name] = where

    def read(self, path, position, size):
        if path in self.downloaded:
            compressed = self.downloaded[path][position:position + size]
        else:
            if path not in self.readers:
                self.readers[path] = open(path, 'rb')
            self.readers[path].seek(position)
            compressed = self.readers[path].read(size)
        return np.load(io.BytesIO(zstandard.ZstdDecompressor().decompress(compressed)), allow_pickle=False)

    def write(self, chunk, name, array):
        # A column that cannot be saved is lost for the cache only: the processor goes on with the array
        # it has, and the next run reads the column again from the NanoAOD file. The error must not
        # leave this function, or coffea takes the input file for a bad one and skips the chunk.
        if chunk in self.not_saved:
            return
        try:
            if chunk not in self.writers and self.remote:
                self.to_send[chunk] = io.BytesIO()
                self.writers[chunk] = tarfile.open(fileobj=self.to_send[chunk], mode='w')
            if chunk not in self.writers:
                self.writers[chunk] = self.new_tar_file(chunk)
            uncompressed = io.BytesIO()
            np.save(uncompressed, array, allow_pickle=False)
            compressed = zstandard.ZstdCompressor(level=3).compress(uncompressed.getvalue())
            column = tarfile.TarInfo(name=name)
            column.size = len(compressed)
            self.writers[chunk].addfile(column, io.BytesIO(compressed))
            if not self.remote:
                self.writers[chunk].fileobj.flush()
        except OSError as error:
            print('Column cache: cannot write the columns of', chunk, '(' + repr(error) + '). This chunk is not saved.', flush=True)
            self.not_saved.add(chunk)

    def new_tar_file(self, chunk):
        # On a shared file system a folder that this or another process has just created can take a
        # moment to appear: five attempts, one second apart.
        for attempt in range(5):
            try:
                os.makedirs(os.path.dirname(chunk), exist_ok=True)
                return tarfile.open(chunk + '.' + uuid.uuid4().hex + '.tar', 'w')
            except FileNotFoundError:
                if attempt == 4:
                    raise
                time.sleep(1)

    def send(self):
        # Through xrootd: the columns added by this object go to the storage, as one new tar file per
        # chunk. The folders are created if they are not there.
        for chunk, content in self.to_send.items():
            path = chunk + '.' + uuid.uuid4().hex + '.tar'
            # A storage that many workers write to at once can be slow to answer, or refuse a folder
            # that another worker is creating: three attempts, ten seconds apart. An attempt that
            # fails can leave an empty file: the next one replaces it (DELETE).
            for attempt in range(3):
                with client.File() as file:
                    status, nothing = file.open(path, OpenFlags.DELETE | OpenFlags.MAKEPATH, timeout=300)
                    if status.ok:
                        status, nothing = file.write(content.getvalue(), timeout=600)
                    if status.ok:
                        status, nothing = file.close(timeout=600)
                if status.ok:
                    break
                time.sleep(10)
            if not status.ok:
                print('Column cache: cannot send', path, '(' + status.message.strip() + '). This chunk is not saved.', flush=True)
                # Nothing is left behind
                server, name = server_and_path(path)
                client.FileSystem(server).rm(name, timeout=60)
        self.to_send = {}

    def __del__(self):
        # Python calls this when the object is no longer used. Whatever the processor has not sent
        # itself (it stopped before the end of the chunk) is sent now.
        if self.to_send:
            self.send()

    def find_blanked(self, key):
        # A column saved with only the selected events can be used if the processor has declared
        # its selection, and every event selected now was selected when the column was saved.
        if self.selected is None:
            return None
        for path, position, size in self.blanked.get(key, []):
            if path not in self.selections:
                continue
            if path not in self.covers:
                selected_when_saved = self.read(*self.selections[path])
                self.covers[path] = len(selected_when_saved) == len(self.selected) and not np.any(self.selected & ~selected_when_saved)
            if self.covers[path]:
                return path, position, size
        return None

    def blank(self, key, array):
        # Returns a copy of the column with the values of the events that are not selected set to
        # zero, or None if the column is not of a kind handled here (it is then saved whole).
        parts = key.split('/')
        if len(parts) != 5 or array.ndim != 1:
            return None
        file_id, tree, entry_range, attribute, how_to_read = parts
        steps = unquote(how_to_read).split(',')
        if attribute != 'data':
            return None
        if steps[1:] == ['!load']:
            # One value per event, e.g. PuppiMET_pt
            selected_values = self.selected
        elif steps[1:] == ['!load', '!content']:
            # Several values per event: the number of values of every event comes from offsets, which
            # must already have been read. For the branch of a collection, e.g. Jet_pt, they are the
            # ones of the collection (nJet); a branch on its own, e.g. LHEPdfWeight, has its own.
            collection = steps[0].split('_')[0]
            offsets_of_collection = '/'.join([file_id, tree, entry_range, 'offsets', quote('n' + collection + ',!load,!counts2offsets,!skip,!offsets', safe='')])
            offsets_of_branch = '/'.join([file_id, tree, entry_range, 'offsets', quote(steps[0] + ',!load,!offsets', safe='')])
            if offsets_of_collection in self.in_memory:
                offsets = self.in_memory[offsets_of_collection]
            elif offsets_of_branch in self.in_memory:
                offsets = self.in_memory[offsets_of_branch]
            else:
                return None
            if len(offsets) != len(self.selected) + 1:
                return None
            selected_values = np.repeat(self.selected, np.diff(offsets))
        else:
            return None
        if len(selected_values) != len(array):
            return None
        blanked = array.copy()
        blanked[~selected_values] = 0
        return blanked

    def __contains__(self, key):
        self.list_chunk(key)
        return key in self.in_memory or key in self.whole or self.find_blanked(key) is not None

    def __getitem__(self, key):
        self.list_chunk(key)
        if key in self.in_memory:
            return self.in_memory[key]
        if key in self.whole:
            array = self.read(*self.whole[key])
        else:
            where = self.find_blanked(key)
            if where is None:
                raise KeyError(key)
            array = self.read(*where)
        self.in_memory[key] = array
        return array

    def __setitem__(self, key, array):
        self.in_memory[key] = array
        if array.dtype == object:
            return
        if self.selected is None:
            self.before_selection[key] = array
            return
        self.save(key, array)

    def save(self, key, array):
        chunk = self.chunk_files(key)
        blanked = None
        if self.selected is not None:
            blanked = self.blank(key, array)
        if blanked is None:
            self.write(chunk, key, array)
        else:
            if chunk not in self.selection_saved:
                self.write(chunk, '/'.join(key.split('/')[:3]) + '/selection', self.selected)
                self.selection_saved.add(chunk)
            self.write(chunk, key + '/selected-events-only', blanked)

    def __delitem__(self, key):
        del self.in_memory[key]

    def __iter__(self):
        return iter(set(self.in_memory) | set(self.whole) | set(self.blanked))

    def __len__(self):
        return len(set(self.in_memory) | set(self.whole) | set(self.blanked))
