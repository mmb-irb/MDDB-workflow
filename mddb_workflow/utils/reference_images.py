"""Images of the PDB references.

Images are saved next to the references file and the reference points to them with a 'file:' value,
so the loader uploads the image together with the reference.
Images come from PDBe, which makes them with Mol* and a transparent background,
so they look good over dark backgrounds too.
"""
from io import BytesIO
from os import makedirs

import numpy as np
import requests
from PIL import Image

from mddb_workflow.utils.auxiliar import retry_request, warn
from mddb_workflow.utils.constants import WEBP_QUALITY

# Directory where the images are saved, next to the references file
REFERENCE_IMAGES_DIRECTORY = 'reference_images'

# Size in pixels of the PDBe images (they also have 200 and 1600)
PDBE_IMAGE_SIZE = 800

# PDBe images have the x and y axes drawn in the bottom left corner
# These are the boxes around the y (green) and x (red) arrows and the blue square where they meet,
# as fractions of the image size
# They are a bit bigger than the axes since the axes may move a pixel or two from one image to another
# Every box is (left, top, right, bottom)
AXES_BOXES = [
    (0.0375, 0.845, 0.0675, 0.945),
    (0.055, 0.932, 0.155, 0.963),
    (0.045, 0.94, 0.06, 0.955),
]


def remove_axes(image: Image.Image) -> Image.Image:
    """Make the axes of a PDBe image transparent."""
    rgba = np.asarray(image.convert('RGBA')).copy()
    height, width = rgba.shape[:2]
    for left, top, right, bottom in AXES_BOXES:
        rgba[round(top * height):round(bottom * height), round(left * width):round(right * width), 3] = 0
    return Image.fromarray(rgba, 'RGBA')


@retry_request
def download_image(url: str) -> Image.Image:
    """Download an image."""
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    return Image.open(BytesIO(response.content))


def save_pdb_image(pdb_id: str, references_directory: str) -> str | None:
    """Save the image of the first assembly of a PDB entry coloured by chain, as shown in the PDBe web.
    Return the value for the reference 'image' field, with the path relative to the references file.
    The image is optional: if it cannot be downloaded (e.g. no internet) a warning is shown and None is returned.
    """
    url = ('https://www.ebi.ac.uk/pdbe/static/entry/'
        f'{pdb_id.lower()}_assembly_1_chain_front_image-{PDBE_IMAGE_SIZE}x{PDBE_IMAGE_SIZE}.png')
    try:
        image = remove_axes(download_image(url))
    except (requests.exceptions.RequestException, ConnectionError, TimeoutError) as error:
        warn(f'Could not download the image of PDB {pdb_id}, the reference will have no image: {error}')
        return None
    images_directory = f'{references_directory}/{REFERENCE_IMAGES_DIRECTORY}'
    makedirs(images_directory, exist_ok=True)
    filename = f'pdb_{pdb_id}.webp'
    image.save(f'{images_directory}/{filename}', 'WEBP', quality=WEBP_QUALITY)
    return f'file:{REFERENCE_IMAGES_DIRECTORY}/{filename}'
