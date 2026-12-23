"""Tests for the protein mapping: the check of forced references and the UniProt requests."""

import io
import json
import urllib.request
from urllib.error import HTTPError
import pytest
from mddb_workflow.tools.generate_map import ProteinMapper, align, get_uniprot_reference, read_uniprot_response
from mddb_workflow.utils.auxiliar import InputError, RequestError


def make_mapper(forced_references: list | dict, matched_uniprot_ids: list[str]) -> ProteinMapper:
    """Build a mapper with the given forced references and one chain matched to each uniprot id.
    Skip the constructor, which needs a structure and connects to the internet.
    """
    mapper = ProteinMapper.__new__(ProteinMapper)
    mapper.input_protein_references = forced_references
    mapper.strict_references = type(forced_references) is dict
    mapper.protein_parsed_chains = [{'match': {'ref': {'uniprot': uniprot_id}}} for uniprot_id in matched_uniprot_ids]
    return mapper


def test_forced_reference_matched():
    make_mapper(['P12345'], ['P12345'])._check_forced_references_matched()


def test_forced_reference_matched_by_isoform():
    """A chain may align better to an isoform of the forced reference (e.g. IDRome A6/NG/B0/215_276)."""
    make_mapper(['A6NGB0'], ['A6NGB0-1'])._check_forced_references_matched()
    make_mapper({'A': 'A6NGB0'}, ['A6NGB0-1'])._check_forced_references_matched()


def test_forced_reference_not_matched():
    """A different protein, e.g. a blast hit of a paralog, is still not a match of the forced reference."""
    with pytest.raises(InputError):
        make_mapper(['A0A0B4J2F2'], ['P57059'])._check_forced_references_matched()


def fake_uniprot(monkeypatch, responses: list) -> list:
    """Make UniProt answer the given HTTP error codes or JSON data, in order, and skip the waits.
    Return the list of waits, which is filled as the request is tried again.
    """
    waits = []
    monkeypatch.setattr('mddb_workflow.utils.auxiliar.time.sleep', waits.append)
    def urlopen(request):
        response = responses.pop(0)
        if type(response) is int:
            raise HTTPError(request.full_url, response, 'Error', {}, None)
        return io.BytesIO(json.dumps(response).encode())
    monkeypatch.setattr(urllib.request, 'urlopen', urlopen)
    return waits


def test_uniprot_request_retried_on_server_error(monkeypatch):
    """EBI answers 503 for a few minutes now and then (e.g. 6 minutes in IDRome batch 02)."""
    waits = fake_uniprot(monkeypatch, [503, 502, {'accession': 'P12345'}])
    request = urllib.request.Request('https://www.ebi.ac.uk/proteins/api/proteins/P12345')
    assert read_uniprot_response(request) == {'accession': 'P12345'}
    assert waits == [15, 30]


def test_uniprot_request_gives_up(monkeypatch):
    """After about 8 minutes of server errors the mapping fails as before."""
    responses = [503] * 6
    waits = fake_uniprot(monkeypatch, responses)
    with pytest.raises(RequestError):
        get_uniprot_reference('P12345')
    assert waits == [15, 30, 60, 120, 240]
    assert responses == []


def test_uniprot_entry_not_found(monkeypatch):
    """A missing entry is not requested again."""
    waits = fake_uniprot(monkeypatch, [404, {'accession': 'P12345'}])
    assert get_uniprot_reference('P12345') is None
    assert waits == []


def test_align_ambiguous_residue_letters():
    """Ambiguous residue letters (B, Z, J) in a sequence (e.g. the reference of PLAS-20K 2pka) are aligned as unknown
    residues instead of raising an error, keeping the residue indices.
    """
    reference = 'APPIQSRIIGGRECEKNSHPWQVAIYHYSSFQCGGVLVNPKWVLTAAHCKNDNYEVWLGRHNLFENENTAQFFGVTADFPHPGFNLSLLKXHTKADGKDYSHDLMLLRLQSPAKITDAVKVLELPTQEPELGSTCEASGWGSIEPGPDBFEFPDEIQCVQLTLLQNTFCABAHPBKVTESMLCAGYLPGGKDTCMGDSGGPLICNGMWQGITSWGHTPCGSANKPSIYTKLIFYLDWINDTITENP'
    new = reference.replace('B', 'D').replace('X', 'A')
    # The mapping gives the reference residue numbers, which start at 1
    mapping, _ = align(reference, new)
    assert mapping == list(range(1, len(new) + 1))
    # Also in the new sequence, where they are not mapped (like X)
    fragment = 'IIGGRZCEKJSHPWQVAIYHY'
    mapping, _ = align(new, fragment)
    start = new.index('IIGGR') + 1
    assert mapping == [None if letter in 'ZJ' else start + i for i, letter in enumerate(fragment)]


# Human FABP4 (P15090) first residues
FABP4 = 'MCDAFVGTWKLVSSENFDDYMKEVGVGFATRKVAGMAKPNMIISVNGDVITIKSESTFKN'


@pytest.mark.parametrize('sequence, expected', [
    (FABP4, list(range(1, 61))),
    # Residues missing in the system
    (FABP4[10:], list(range(11, 61))),
    (FABP4[:20] + FABP4[30:], [*range(1, 21), *range(31, 61)]),
    # A mutation, also in the first residue
    ('A' + FABP4[1:30] + 'W' + FABP4[31:], list(range(1, 61))),
    # Residues which are not in the reference: a tag at the start (e.g. MDDB A0GSF), an insertion and a tag at the end
    ('RGSH' + FABP4, [None] * 4 + list(range(1, 61))),
    (FABP4[:30] + 'GGSGG' + FABP4[30:], [*range(1, 31), *[None] * 5, *range(31, 61)]),
    (FABP4 + 'HHHHHH', [*range(1, 61), *[None] * 6]),
])
def test_align_numbers(sequence: str, expected: list):
    """Numbers are the ones in the reference, even if the system has residues which are not there."""
    mapping, _ = align(FABP4, sequence)
    assert mapping == expected
