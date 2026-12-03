import requests

from mddb_workflow.utils import reference_images
from mddb_workflow.utils.reference_images import save_pdb_image


def test_pdb_image_is_optional(tmp_path, monkeypatch):
    """With no internet the PDB image is skipped instead of failing the reference."""
    def raise_connection_error(*args, **kwargs):
        raise requests.exceptions.ConnectionError('No internet connection')
    monkeypatch.setattr(requests, 'get', raise_connection_error)
    monkeypatch.setattr(reference_images, 'download_image', raise_connection_error)
    assert save_pdb_image('1ABC', str(tmp_path)) is None
