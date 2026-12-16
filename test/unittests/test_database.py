"""Tests for how the workflow asks the MDDB database for references."""
import json
from urllib.error import URLError

import pytest

from mddb_workflow.utils import auxiliar, database
from mddb_workflow.utils.auxiliar import DatabaseUnavailableError, MAX_RETRIES

URL = 'https://node.example/api/'


class FakeResponse:
    """Response of a request which answered, read at once."""
    length = None

    def __init__(self, data: dict):
        self.data = json.dumps(data).encode()

    def read(self, *args):
        """Return the whole body the first time and nothing after, as a finished response does."""
        data, self.data = self.data, b''
        return data


@pytest.fixture
def requests(monkeypatch):
    """Record every request instead of sending it, and skip the waits between retries."""
    sent = []
    monkeypatch.setattr(auxiliar.time, 'sleep', lambda seconds: None)

    def record(answer):
        def fake_urlopen(url, *args, **kwargs):
            sent.append((url, kwargs.get('timeout')))
            return answer(url)
        monkeypatch.setattr(database, 'workflow_urlopen', fake_urlopen)
        return sent
    return record


def no_answer(url):
    """Time out, as a server which does not answer at all."""
    raise URLError(TimeoutError('timed out'))


@pytest.mark.unit_int
def test_unavailable_database_is_asked_once_per_run(requests):
    """Only the first lookup checks a database which does not answer, with its retries and a timeout each."""
    sent = requests(no_answer)
    db = database.Database(URL)
    for uniprot in ['P01308', 'P69905', 'P68871']:
        with pytest.raises(DatabaseUnavailableError):
            db.get_reference_data('proteins', uniprot)
    assert sent == [(URL, database.LIVENESS_TIMEOUT)] * MAX_RETRIES
    assert db.unavailable


@pytest.mark.unit_int
def test_available_database_is_checked_before_every_reference(requests):
    """A database which answers keeps being checked, so it can still be found down later in the run.
    Only the liveness checks have a timeout.
    """
    def answer(url):
        if url == URL: return FakeResponse({})
        return FakeResponse({'uniprot': url.rsplit('/', 1)[1]})
    sent = requests(answer)
    db = database.Database(URL)
    assert db.get_reference_data('proteins', 'P01308') == {'uniprot': 'P01308'}
    assert db.get_reference_data('proteins', 'P69905') == {'uniprot': 'P69905'}
    assert sent == [
        (URL, database.LIVENESS_TIMEOUT), (f'{URL}rest/v1/references/proteins/P01308', None),
        (URL, database.LIVENESS_TIMEOUT), (f'{URL}rest/v1/references/proteins/P69905', None),
    ]
    assert not db.unavailable


@pytest.mark.unit_int
def test_database_found_down_later_is_not_asked_again(requests):
    """A database which stops answering during a run is checked once more, then no longer asked."""
    calls = {'n': 0}

    def answer(url):
        calls['n'] += 1
        if calls['n'] == 1: return FakeResponse({})
        if calls['n'] == 2: return FakeResponse({'uniprot': 'P01308'})
        no_answer(url)
    sent = requests(answer)
    db = database.Database(URL)
    assert db.get_reference_data('proteins', 'P01308') == {'uniprot': 'P01308'}
    for uniprot in ['P69905', 'P68871']:
        with pytest.raises(DatabaseUnavailableError):
            db.get_reference_data('proteins', uniprot)
    assert len(sent) == 2 + MAX_RETRIES
