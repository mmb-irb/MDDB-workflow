from mddb_workflow.utils.auxiliar import load_json, save_json
from mddb_workflow.utils.arg_cksum import get_cksum_id, cksum_matches
from mddb_workflow.utils.file import File
from mddb_workflow.utils.type_hints import *
from mddb_workflow.core.dataclass import InChIKeyData
import uuid as uuid_module


class Cache:
    """The cache is used to store data to be reused between different runs."""

    def __init__(self, cache_file: 'File', project_uuid: Optional[str] = None, uuid: Optional[str] = None):
        """Initialize the cache.

        Args:
            cache_file: The cache file.
            project_uuid: The uuid of the parent project, for MD caches.
            uuid: The uuid to use if the cache has none (e.g. the one already registered in a dataset).
                If not passed and the cache has no uuid, a new one is generated.

        """
        # Save the previous cache file
        self.file = cache_file
        # Set an auxiliar file which is used to not overwrite directly the previous cache
        self._aux_file = cache_file.get_prefixed_file('.aux')
        # Set a dict to store the actual cached data
        self.data = {}
        # Set a variable to store the hash of the cache file
        self.filehash = None
        # Load data from the cache file, if it already exists
        self.load()
        if not self.data.get('uuid'):
            # Create a unique id for the Project/MD, unless we already know which one it must be
            self.data['uuid'] = uuid if uuid else str(uuid_module.uuid4())
        if project_uuid is not None:
            # Add Project uuid for this MD
            self.data['project_uuid'] = project_uuid
        # Save the entry for the first time
        self.save()

    def refresh(self):
        """Check if the cache file has changed right before we modify its content.
        If so, then we must read it again before.
        This is checked in case the workflow is running several times in parallel.
        """
        if self.get_filehash() != self.filehash: self.load()

    def get_filehash(self) -> Optional[str]:
        """Get a cksum of the cache file as it is right now in disk."""
        # Use a new file handler every time, since file handlers remember the first cksum they calculate
        return File(self.file.path).get_cksum()

    def retrieve(self, key: str, fallback=None):
        """Read a value from the cache."""
        self.refresh()
        return self.data.get(key, fallback)

    def update(self, key: str, value):
        """Update the cache and save it to disk."""
        self.refresh()
        self.data[key] = value
        self.save()

    def delete(self, key: str):
        """Delete a value in the cache."""
        self.refresh()
        if key not in self.data: return
        del self.data[key]
        self.save()

    def load(self):
        """Load the cache to memory, as a dict."""
        # Load data from the cache file, if it already exists
        if not self.file.exists: return
        # Read the cache in disk
        self.data = load_json(self.file.path)
        # Save a cksum of the current cache file
        self.filehash = self.get_filehash()
        # Make some modifications
        if 'inchikeys_task_output' in self.data:
            self.data['inchikeys_task_output'] = InChIKeyData.load_cache(self.data['inchikeys_task_output'])

    def save(self):
        """Save the cache to disk, as a json file."""
        # Write entries to disk
        # Write to the auxiliar file, thus not overwritting the original cache yet
        save_json(self.data, self._aux_file.path, indent=4)
        # If the new cache is successfully written then replace the old one
        self._aux_file.rename_to(self.file)
        # Save the cksum of the new cache file, so we do not read again our own changes
        self.filehash = self.get_filehash()


def get_cached_function(function: Callable, cache: Cache) -> Callable:
    """Create a cached function.
    The cached function will store input cksums and output in cache.
    The cached function will return cached output when input cksums are identical.
    If there is no cached output for the given input cksums then the function will
    be executed normally and the output will be stored in cache.
    """
    cache_key = function.__name__

    def cached_function(*inputs):
        # Get all input cksums
        current_result = {}
        for i, input in enumerate(inputs, 1):
            input_key = f'input_{i}_cksum'
            input_cksum = get_cksum_id(input)
            current_result[input_key] = input_cksum
        input_values = dict(zip(current_result.keys(), inputs))
        # Find if there is a cached result with identical input keys
        cached_results = cache.retrieve(cache_key, [])
        for cached_result in cached_results:
            # Make sure every input cksum matches
            missmatch = False
            for input_key, new_input_cksum in current_result.items():
                cached_input_cksum = cached_result[input_key]
                # Old caches may have legacy file cksums, which are also accepted
                if not cksum_matches(input_values[input_key], new_input_cksum, cached_input_cksum):
                    missmatch = True
                    break
            if missmatch: continue
            # If we make it this far with no missmatch then it means we have a previous result which matches
            # Replace legacy cksums by new ones, if any
            if any(cached_result[key] != cksum for key, cksum in current_result.items()):
                cached_result.update(current_result)
                cache.update(cache_key, cached_results)
            # Just return the cached output
            return cached_result['output']
        # Otherwise we must run the function
        current_result['output'] = function(*inputs)
        # Save the result in the cache
        cached_results.append(current_result)
        cache.update(cache_key, cached_results)
        # And finally return the output
        return current_result['output']
    return cached_function
