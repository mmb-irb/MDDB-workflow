from sys import argv
from time import time
from datetime import datetime

from mddb_workflow.utils.auxiliar import load_json, save_json, warn, get_git_version
from mddb_workflow.utils.constants import DATE_STYLE
from mddb_workflow.utils.type_hints import *


class Register:
    """The register tracks activity along multiple runs and thus avoids repeating some already succeeded tests
    It is also responsible for storing test failure warnings to be written in metadata.
    """
    def __init__(self, register_file: 'File'):
        # Save the previous register
        self.file = register_file
        # Save the current workflow call
        # Quote those arguments including space, since it means they were quoted when inputed
        quoted_argv = [f"'{arg}'" if ' ' in arg else arg for arg in argv]
        self.call = ' '.join(quoted_argv)
        # Save the current time to identify our registry entry
        self.time = time()
        # Save the date in a human friendly format
        self.date = datetime.today().strftime(DATE_STYLE)
        # Save the current version
        self.version = get_git_version()
        # Set the tests tracker
        self.tests = {}
        # Set the warnings list, which will be filled by failing tests
        self.warnings = []
        # Inherit test results and warning from the register last entry
        if self.file.exists:
            # Read the register in disk
            entries = load_json(self.file.path)
            last_entry = entries[-1]
            # Inherit test results
            for test_name, test_result in last_entry['tests'].items():
                self.tests[test_name] = test_result
            # Inherit warnings
            for warning in last_entry['warnings']:
                # DANI: Para quitarnos de encima warnings con el formato antiguo
                if not warning.get('tag', None):
                    continue
                # Old warnings have no description
                warning.setdefault('description', None)
                self.warnings.append(warning)
        # If the register file does not exist then create a new one
        else:
            save_json([], self.file.path, indent=4)
        # Save the entry for the first time
        self.save()

    def __repr__(self):
        return str(self.to_dict())

    def to_dict(self) -> dict:
        """Get the register values as a dict."""
        # Set a dictionary with the current values
        dictionary = {
            'call': self.call,
            'time': self.time,
            'date': self.date,
            'version': self.version,
            'tests': self.tests,
            'warnings': self.warnings,
        }
        return dictionary

    def update_test(self, key: str, value: Optional[bool | Literal['na']]):
        """Update a test result (passed, failed, not run or 'na' when not applicable) and save the register."""
        self.tests[key] = value
        self.save()

    def get_warnings(self, tag: str) -> list[dict]:
        """Get current warnings filtered by tag."""
        return [warning for warning in self.warnings if warning['tag'] == tag]

    def add_warning(self, tag: str, message: str, description: Optional[str] = None, data: dict = {}):
        """Add warnings with the right format and save the register.
        A flag is to be passed to handle further removal of warnings.
        The message is a short title while the description holds further details.
        Additional data (e.g. frames or atom selections) is saved next to the rest of warning fields.
        """
        warn(message if description is None else f'{message}\n{description}')
        warning = {'tag': tag, 'message': message, 'description': description}
        repeated_keys = set(warning) & set(data)
        if repeated_keys: raise ValueError(f'Warning data can not have the keys {", ".join(repeated_keys)}')
        warning.update(data)
        # If we already had this warning then replace it with the new one
        # Note that the warnings list is not declared again (see remove_warnings)
        for index, previous_warning in enumerate(self.warnings):
            if previous_warning['tag'] == tag and previous_warning['message'] == message:
                self.warnings[index] = warning
                self.save()
                return
        # Add a new warning
        self.warnings.append(warning)
        self.save()

    def remove_warnings(self, tag: str):
        """Remove warnings filtered by tag and save the register."""
        # WARNING: Do not declare again the warnings list to remove values
        # WARNING: i.e. don't do a comprehension list
        # WARNING: Otherwise if the warnings list is saved somewhere else they will be disconnected
        while True:
            target_warning = next((warning for warning in self.warnings if warning['tag'] == tag), None)
            if not target_warning: break
            self.warnings.remove(target_warning)
        self.save()

    def save(self):
        """Save the register to a json file."""
        # Read the register in disk again
        # Note that we do not save previous entries since the register may have changed
        # This may happen in the event of several workflows running in paralel
        entries = load_json(self.file.path)
        other_entries = [entry for entry in entries if entry.get('time') != self.time]
        # Set a new entry for the current run
        current_entry = self.to_dict()
        # Write entries to disk
        save_json(other_entries + [current_entry], self.file.path, indent=4)
