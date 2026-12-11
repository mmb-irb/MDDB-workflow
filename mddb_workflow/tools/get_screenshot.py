from subprocess import run, PIPE
from os import environ, remove
from os.path import exists
from PIL import Image
import math
import numpy as np

from mddb_workflow.utils.auxiliar import ToolError, InputError, get_auxiliar_filepath
from mddb_workflow.utils.constants import WEBP_QUALITY
from mddb_workflow.utils.type_hints import *

# The Convex Hull is a polygon which covers all the given point and Convex Hull is the smallest polygon.
# SciPy provides a method "scipy. spatial. ConvexHull()" to create a Convex Hull
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist

# Use this to draw some shapes as references in the screenshot
# This is useful for debugging purposes only
debug = False


# VMD ColorID and Material used to draw every structure beyond the first one (the "overlay" frames)
# This makes overlaid frames visually distinguishable from the main (first) structure
OVERLAY_COLOR_ID = 6  # silver
OVERLAY_MATERIAL = 'Transparent'


def get_screenshot(
    structure: 'Structure',
    output_file: 'File',
    cg_selection: 'Selection',
    # You may pass the camera rotation, translation and zoom parameters so they are not calculated again
    # This is useful to keep screenshots coherent between different clusters/markov states
    # Note that a slight movement in the molecule may make the rotation logic here use a different angle
    # Thus the image could be radically different and misleading, since the change could be minimal
    parameters: Optional[dict] = None,
    # Optionally pass another structure (e.g. a different frame of the same molecule) to render it
    # overlaid, as a transparent silhouette, behind the main structure
    reference_structure: Optional['Structure'] = None,
) -> dict:
    """Obtain a screenshot from the pdb file using VMD. This screenshot of the system is uploaded to the database.
    If a reference_structure is provided it is overlaid behind the main structure as a flat-colored,
    transparent silhouette (e.g. to compare two frames of the same molecule).
    Returns the rotation values used to take the photo so they can be saved and reused.
    """
    # Check the output screenshot file extension is WebP
    if output_file.format != 'webp':
        raise InputError(f'You must provide a .webp file name. {output_file.format} format is not supported')

    # The main structure is always rendered normally; the reference structure, if any, is overlaid
    structures = [structure] + ([reference_structure] if reference_structure is not None else [])

    # The image is rendered twice, over white and over black, to find the transparency of every pixel
    auxiliar_tga_filepath = get_auxiliar_filepath('.transition_screenshot.tga')
    auxiliar_black_tga_filepath = get_auxiliar_filepath('.transition_screenshot_black.tga')

    # Set the solvent selection and totally remove it from every structure
    # This way not only we hide it from the representation, but we also prevent the center to be far away from the camera
    # Produce one structure file per overlaid structure to feed VMD
    filtered_structures = []
    auxiliar_structure_filepaths = []
    for i, struct in enumerate(structures):
        solvent_selection = struct.select_water_and_counter_ions()
        filtered_structure = struct.filter_away(solvent_selection)
        filtered_structures.append(filtered_structure)
        auxiliar_structure_filepath = get_auxiliar_filepath(f'.screenshot_structure_{i}.{filtered_structure.get_vmd_format()}')
        filtered_structure.generate_file(auxiliar_structure_filepath, show_warnings=False, accept_limitations=True)
        auxiliar_structure_filepaths.append(auxiliar_structure_filepath)
    # Keep the first filtered structure at hand: selections (cartoon, CG, etc.) are topology-based
    # so they are identical across overlaid frames and only need to be computed once
    filtered_structure = filtered_structures[0]

    # Number of pixels to scale in x
    x_number_pixels = 350
    # Number of pixels to scale in y
    y_number_pixels = 350

    # Save the current value of the VMDSCRSIZE enviornmental variable
    VMDSCRSIZE_backup = environ.get('VMDSCRSIZE', '')

    # Set an enviornment variable to handle the window size
    # WARNING: Use this system instead of the 'display resize' command
    # This command silently kills VMD when it is run in sbatch (but not in salloc)
    # The cause is not clear but this command may depend on OpenGL rendering features which are not supported in sbatch
    # https://www.ks.uiuc.edu/Training/Tutorials/vmd/tutorial-html/node8.html
    environ['VMDSCRSIZE'] = str(x_number_pixels) + " " + str(y_number_pixels)

    # Prepare a Tcl script in order to execute different commands in the terminal of VMD

    # Generate a file name for the commands file
    commands_filename_1 = get_auxiliar_filepath('.commands_1.vmd')

    # Set a file to save the result obtained when calculating the center
    center_filename = get_auxiliar_filepath('.center_point_filename.txt')
    with open(commands_filename_1, "w") as file:
        # Molecule 0 is already loaded (it was passed as the VMD startup argument)
        # Load any further overlaid structures as additional molecules
        for auxiliar_structure_filepath in auxiliar_structure_filepaths[1:]:
            file.write(f'mol new {auxiliar_structure_filepath} \n')
        # Export the center to a file
        file.write(f'set center_file [open {center_filename} w] \n')
        # Find and export the center of every loaded molecule, one line per molecule
        for molid in range(len(structures)):
            file.write(f'set sel{molid} [atomselect {molid} all] \n')
            file.write(f'set center{molid} [measure center $sel{molid}] \n')
            file.write(f'puts $center_file $center{molid} \n')
        # Exit VMD
        file.write('exit \n')

    # Run VMD
    process = run([
        "vmd",
        auxiliar_structure_filepaths[0],
        "-e",
        commands_filename_1,
        "-dispdev",
        "none"
    ], stdout=PIPE, stderr=PIPE)
    logs = process.stdout.decode()

    # If the center file was not generated then something went wrong with VMD
    if not exists(center_filename):
        print(logs)
        error_logs = process.stderr.decode()
        print(error_logs)
        raise ToolError('Something went wrong with VMD while generating the center point file')

    # Read the generated file to get the center of every molecule and average them
    # Since all overlaid structures share the same topology (same atoms, same masses)
    # this average is equivalent to the center of mass of the whole combined set
    with open(center_filename, "r") as file:
        molecule_centers = []
        for line in file:
            values = line.split()
            if values:
                molecule_centers.append([float(v) for v in values])
    vmd_center_coordinates = np.mean(molecule_centers, axis=0).tolist()

    # Set the camera rotation, translation and zoom values to get the optimal picture
    angle = None
    angle2 = None
    y_axis_difference_vector = None
    x_axis_difference_vector = None
    scale = None

    # If precalculated values are passed then use them
    if parameters:
        angle = parameters['angle']
        angle2 = parameters['angle2']
        y_axis_difference_vector = parameters['y_axis_difference_vector']
        x_axis_difference_vector = parameters['x_axis_difference_vector']
        scale = parameters['scale']

    # We must calculate these values otherwise
    else:

        # Obtain all coordinates from each atom of every overlaid structure combined
        # This way the camera frames the whole overlay, not just the first structure
        coordinates = [list(atom.coords) for fs in filtered_structures for atom in fs.atoms]
        # Convert the list into a Numpy Array, since Scipy library just works with this type of data structure
        coordinates_np = np.array(coordinates)

        # Iterate over all coordinates to store in a dictionary as a key a tuple with the coordinates with the index as its value
        d = {}
        for index, coordinate in enumerate(coordinates):
            d[tuple(coordinate)] = index

        # Compute the hull of the molecule
        hull = ConvexHull(coordinates_np)
        # Extract the points forming the hull
        hullpoints = coordinates_np[hull.vertices, :]
        # Naive way of finding the best pair in O(H^2) time if H is number of points on hull
        hull_best_points = cdist(hullpoints, hullpoints, metric='euclidean')
        # Get the farthest apart points
        bestpair = np.unravel_index(hull_best_points.argmax(), hull_best_points.shape)
        # Convert the first point coordinates from Numpy array to list
        first_point = hullpoints[bestpair[0]].tolist()
        # Now into tuple
        first_point = tuple(first_point)
        # Convert the second point coordinates from Numpy array to list
        second_point = hullpoints[bestpair[1]].tolist()
        # Now into tuple
        second_point = tuple(second_point)

        # TRIGONOMETRY TO COMPUTE THE ANGLE WE NEED TO ROTATE

        # FIRST ROTATION
        # Looking at the x-z plane, consider we have a rectangle triangle where the segment between the
        # first and second points is the hypotenuse and the sides of traingle are paralel to x and z axes
        # Calculate the grades we must rotate the molecule to align the two points in the x axis

        # Get the hypotenuse
        # Note that the hypotenuse is calculated as a projection of the segment in the x-z plane
        # This is lower than the actual distance between the points
        hypotenuse = calculate_distance(first_point, second_point, ['x', 'z'])

        # Get the z-side which it is just the difference in the z coordinates
        z_side = abs(first_point[2] - second_point[2])

        # Obtain the angle that we are interested in order to rotate the molecule
        # Apply trigonometry, compute the arcsinus of the division between the opposite side and the hypothenuse
        angle = math.degrees(math.asin(z_side/hypotenuse)) if hypotenuse > 0 else 0

        # Set the right rotation direction
        most_negative_x_point = first_point if first_point[0] <= second_point[0] else second_point
        most_negative_z_point = first_point if first_point[2] <= second_point[2] else second_point
        if most_negative_x_point != most_negative_z_point:
            angle = -angle

        # SECOND ROTATION
        # Now looking at the x-y plane, consider we have a rectangle triangle where the segment between the
        # first and second points is the hypotenuse and the sides of traingle are paralel to x and y axes
        # Calculate the grades we must rotate the molecule to align the two points in the x axis

        # Note that once the rotation for this triangle is solved we add an extra 45 grades
        # This is becase we want the molecule to be aligned with the diagonal of the image, not the x axis

        # Get the hypotenuse
        # Note that here we use all dimensions and not the projection in x-y plane
        # This is because VMD rotates using its current rotation as reference, not the absolute
        # Thus the segment is already in "our" x-y plane after the previous rotation
        # Actually removing the z would be wrong since this z is not "our" z
        # It is hard to understand only with words but trust
        hypotenuse2 = calculate_distance(first_point, second_point, ['x', 'y', 'z'])

        # Get the y-side which it is just the difference in the y coordinates
        y_side = abs(first_point[1] - second_point[1])

        # Obtain the angle that we are interested in order to rotate the molecule
        # Apply trigonometry, compute the arcsinus of the division between the opposite side and the hypothenuse
        angle2 = math.degrees(math.asin(y_side/hypotenuse2)) if hypotenuse2 > 0 else 0

        # Set the right rotation direction
        most_negative_x_point = first_point if first_point[0] <= second_point[0] else second_point
        most_positive_y_point = first_point if first_point[1] >= second_point[1] else second_point
        if most_negative_x_point != most_positive_y_point:
            angle2 = -angle2
        # As we want it diagonal with respect y and x we add 45 degrees
        angle2 += 45

        # Vector that we are going to use as x axis
        absolute_x_axis = (1, 0, 0)
        # Vector that we are going to use as y axis
        absolute_y_axis = (0, 1, 0)

        # Initial normal vector representing the direction of the camera view
        # Note that when we enter VMD the z axis is pointing towards us
        initial_normal_vector = (0, 0, -1)

        # Rotate normal vector in order to have it in the same direction as the camera after the first rotation
        # Note that the angle here and below is negative
        # Rotating in VMD by the y axis is counter intuitive: negative means clockwise
        rotated_normal_vector = rotate_vector(initial_normal_vector, -angle, absolute_y_axis)

        # Rotate x axis around y axis
        first_rotated_x_axis = rotate_vector(absolute_x_axis, -angle, absolute_y_axis)
        # Note that there is no need to apply the first rotation to the y axis since we rotate around the y axis

        # Now, for the second rotation we must use the rotated normal vector as pivot
        # This emulates how VMD rotates around the recently moved camera axis, not the global axis
        # Obtain rotation matrix to perform the second rotation we have done previously
        rotated_x_axis = rotate_vector(first_rotated_x_axis, angle2, rotated_normal_vector)
        # Perform just the same procedure as before
        rotated_y_axis = rotate_vector(absolute_y_axis, angle2, rotated_normal_vector)

        ##########################################################

        # Project all atom coordinates in each rotated axis to find the range of coordinates and thus its center
        # Formula from https://gamedev.stackexchange.com/questions/72528/how-can-i-project-a-3d-point-onto-a-3d-line
        # A + dot(AP,AB) / dot(AB,AB) * AB

        # The point to set the line does not matter. It could be (0,0,0)
        # However, we use the vmd center so then we can take the projected points as references for debugging
        A_point = vmd_center_coordinates

        # As we are going to compute a line in Y axis we just set AB_vector equal to the rotated y axis
        AB_vector = rotated_y_axis

        def get_projected_point(P_point: Coords) -> Coords:
            """Project a point into a line.

            WARNING: It has been observed experimentally that this function is not working as expected
            WARNING: Points are projected in the line but very shifted
            WARNING: However the error is the same for the molecule points and the view center
            WARNING: For this reason the resulting difference is correct and it works
            """
            AP_vector = [A_point[i] + P_point[i] for i in range(3)]
            AP_AB_dot_product = np.dot(AP_vector, AB_vector)
            AB_AB_dot_product = np.dot(AB_vector, AB_vector)
            scalar = AP_AB_dot_product / AB_AB_dot_product
            projected_vector = [AB_vector[i] * scalar for i in range(3)]
            projected_point = [A_point[i] + projected_vector[i] for i in range(3)]
            return projected_point

        # Project all atom coordinates in the rotated y axis
        projected_points = [get_projected_point(P_point) for P_point in coordinates]
        projected_points.sort(key=lambda projected_points: projected_points[0])
        projected_points.sort(key=lambda projected_points: projected_points[1])
        projected_points.sort(key=lambda projected_points: projected_points[2])
        # Get the most distant projected points
        max_ypoint = projected_points[0]
        min_ypoint = projected_points[-1]
        # Find the center between the most distant points
        y_axis_center = [(max_ypoint[i] + min_ypoint[i]) / 2 for i in range(3)]

        # Project the center of the view in the rotated y axis
        y_axis_projected_center = get_projected_point(vmd_center_coordinates)
        # Calculate the difference between the molecule center and the view center in the rotated y axis
        y_axis_difference_vector = [y_axis_projected_center[i] - y_axis_center[i] for i in range(3)]

        # Repeat the whole process with the rotated x axis

        # Project all atom coordinates in the rotated x axis
        AB_vector = rotated_x_axis
        projected_points2 = [get_projected_point(P_point) for P_point in coordinates]
        projected_points2.sort(key=lambda projected_points2: projected_points2[0])
        projected_points2.sort(key=lambda projected_points2: projected_points2[1])
        projected_points2.sort(key=lambda projected_points2: projected_points2[2])
        # Get the most distant projected points
        max_xpoint = projected_points2[0]
        min_xpoint = projected_points2[-1]
        # Find the center between the most distant points
        x_axis_center = [(max_xpoint[i] + min_xpoint[i]) / 2 for i in range(3)]

        # Project the center of the view in the rotated x axis
        x_axis_projected_center = get_projected_point(vmd_center_coordinates)
        # Calculate the difference between the molecule center and the view center in the rotated x axis
        x_axis_difference_vector = [x_axis_projected_center[i] - x_axis_center[i] for i in range(3)]

        # Calculate height and width and get the widest dimension
        width = calculate_distance(max_xpoint, min_xpoint, ['x', 'y', 'z'])
        height = calculate_distance(max_ypoint, min_ypoint, ['x', 'y', 'z'])
        widest = max(width, height)
        # Set how close to the molecule we want the camera to be
        # This value has been found experimentally and it keeps a small white margin
        zoom = 2.8
        # Set the scale
        scale = zoom / widest

    # We must find also what is representable through cartoon and what is not
    # Relying in 'protein or nucleic' is not safe enough
    # For some structures large regions could remain invisible
    # e.g. a large peptide noted as a single residue
    # Note that we also include terminals in the cartoon selection although they are not representable
    # This is because terminals are better hidden than represented as ligands, this would be missleading
    cartoon_selection = filtered_structure.select_cartoon(include_terminals=True)
    non_cartoon_selection = filtered_structure.invert_selection(cartoon_selection)
    # Also coarse grain beads have to be considered
    # We cannot paint them by their elements so we must rely in atom names or chains
    non_cartoon_selection -= cg_selection
    # Set a file name for the VMD script file
    commands_filename_2 = get_auxiliar_filepath('.commands_2.vmd')

    # Now write the VMD script for the rotation
    with open(commands_filename_2, "w") as file:
        # Set the Background of the molecule to white color
        file.write('color Display Background white \n')
        # Delete the axes drawing in the VMD window
        file.write('axes location Off \n')
        # Molecule 0 is already loaded (it was passed as the VMD startup argument)
        # Load any further overlaid structures as additional molecules
        for auxiliar_structure_filepath in auxiliar_structure_filepaths[1:]:
            file.write(f'mol new {auxiliar_structure_filepath} \n')

        # Add representations molecule by molecule
        # Molecule 0 (the main structure) keeps its normal, multi-colored look
        # Any further molecule (an overlaid frame) is drawn as a flat, transparent silhouette
        for molid in range(len(structures)):
            is_overlay = molid > 0
            # Eliminate the default representation to perform changes in the representation, color and material
            file.write(f'mol delrep 0 {molid} \n')
            # First add a specific representation for polymers (protein and nucleic acids)
            if cartoon_selection:
                # Change the default representation model to Newcartoon
                file.write('mol representation Newcartoon \n')
                # Change the default atom coloring method setting to Chain, unless this is an overlaid frame
                file.write(f'mol color {"ColorID " + str(OVERLAY_COLOR_ID) if is_overlay else "Chain"} \n')
                # Set the default atom selection to atoms to be represented as cartoon
                file.write(f'mol selection "{cartoon_selection.to_vmd()}" \n')
                # Change the current material of the representation of the molecule
                file.write(f'mol material {OVERLAY_MATERIAL if is_overlay else "Opaque"} \n')
                # Using the new changes performed previously add a new representation to the molecule
                file.write(f'mol addrep {molid} \n')
            # In case we have any non-cartoon selection to represent...
            if non_cartoon_selection:
                # Change the default representation model to CPK (ball and stick)
                file.write('mol representation cpk \n')
                # Change the default atom coloring method setting to element, unless this is an overlaid frame
                file.write(f'mol color {"ColorID " + str(OVERLAY_COLOR_ID) if is_overlay else "element"} \n')
                # Set the default atom selection to atoms to be represented as CPK
                file.write(f'mol selection "{non_cartoon_selection.to_vmd()}" \n')
                # Change the current material of the representation of the molecule
                file.write(f'mol material {OVERLAY_MATERIAL if is_overlay else "Opaque"} \n')
                # Using the new changes performed previously add a new representation to the molecule
                file.write(f'mol addrep {molid} \n')
            # In case we have coarse grain beads
            if cg_selection:
                # Change the default representation model to CPK (ball and stick)
                file.write('mol representation cpk \n')
                if is_overlay:
                    file.write(f'mol color ColorID {OVERLAY_COLOR_ID} \n')
                else:
                    # Coloring by name is only useful when beads have different names
                    # If all coarse grain beads share the same name we would get a single color
                    # In this case it is more informative to color them by chain
                    cg_atoms = [structures[0].atoms[index] for index in cg_selection.atom_indices]
                    cg_atom_names = set(atom.name for atom in cg_atoms)
                    file.write(f'mol color {"Chain" if len(cg_atom_names) == 1 else "name"} \n')
                # Set the default atom selection to atoms to be represented as CPK
                file.write(f'mol selection "{cg_selection.to_vmd()}" \n')
                # Change the current material of the representation of the molecule
                file.write(f'mol material {OVERLAY_MATERIAL if is_overlay else "Opaque"} \n')
                # Using the new changes performed previously add a new representation to the molecule
                file.write(f'mol addrep {molid} \n')

        # Change projection from perspective (used by VMD by default) to orthographic
        file.write('display projection orthographic \n')
        # First rotation of the molecule to set it perpendicular with respect to z axis
        # This is a display-level (camera) transform so it affects every loaded molecule at once
        file.write(f'rotate y by {angle} \n')
        # Second rotatoin of the molecule to set it diagonal with respect to z axis
        file.write(f'rotate z by {angle2} \n')
        # Move every molecule's own atoms to rectify the difference
        # Unlike rotation, 'moveby' mutates the atom coordinates of a specific molecule's selection
        # so it must be repeated once per overlaid molecule to keep them all correctly centered
        for molid in range(len(structures)):
            file.write(f'set sel{molid} [atomselect {molid} all] \n')
            file.write('$sel' + str(molid) + ' moveby { ' + tuple_to_vmd(y_axis_difference_vector) + ' } \n')
            file.write('$sel' + str(molid) + ' moveby { ' + tuple_to_vmd(x_axis_difference_vector) + ' } \n')
        # Set the scale
        file.write(f'scale to {scale} \n')

        # Show the theoretical view center if we are debugging
        if debug:
            # Note that all draw commands work with coordinates and thus they are absolute, not relative to camera
            # Draw the center
            file.write('draw sphere {' + tuple_to_vmd(vmd_center_coordinates) + '} radius 5\n')

            def display_vector(vector: tuple, color: str):
                """Display a vector."""
                ref_right_vector = multiply_vector(vector, 100)
                ref_right_point = point_adds_vector(vmd_center_coordinates, ref_right_vector)
                ref_left_vector = multiply_vector(vector, -100)
                ref_left_point = point_adds_vector(vmd_center_coordinates, ref_left_vector)
                file.write('draw color ' + color + '\n')
                file.write('draw line {' + tuple_to_vmd(ref_right_point) + '} {' + tuple_to_vmd(ref_left_point) + '}\n')
            # Draw the rotated axes
            # display_vector(first_rotated_x_axis, 'orange')
            display_vector(rotated_x_axis, 'red')
            display_vector(rotated_y_axis, 'green')
            # Draw projected point ranges
            # file.write('draw color red\n')
            # file.write('draw line {' + tuple_to_vmd(min_xpoint) + '} {' + tuple_to_vmd(max_xpoint) + '}\n')
            # file.write('draw color green\n')
            # file.write('draw line {' + tuple_to_vmd(min_ypoint) + '} {' + tuple_to_vmd(max_ypoint) + '}\n')

        # Finally generate the image from the current view
        file.write(f'render TachyonInternal {auxiliar_tga_filepath} \n')
        # Render it again over black
        file.write('color Display Background black \n')
        file.write(f'render TachyonInternal {auxiliar_black_tga_filepath} \n')
        # Exit VMD
        file.write('exit\n')

    # Run VMD
    process = run([
        "vmd",
        auxiliar_structure_filepaths[0],
        "-e",
        commands_filename_2,
        "-dispdev",
        "none"
    ], stdout=PIPE, stderr=PIPE)
    logs = process.stdout.decode()
    # If the output file does not exist at this point then it means something went wrong with VMD
    if not exists(auxiliar_tga_filepath) or not exists(auxiliar_black_tga_filepath):
        print(logs)
        error_logs = process.stderr.decode()
        print(error_logs)
        raise ToolError('Something went wrong with VMD while taking the screenshot')

    # Make the background transparent and save the image
    image = transparent_from_backgrounds(Image.open(auxiliar_tga_filepath), Image.open(auxiliar_black_tga_filepath))
    image.save(output_file.path, 'WEBP', quality=WEBP_QUALITY)

    # Remove trash files
    trash_files = [*auxiliar_structure_filepaths, commands_filename_1, commands_filename_2, auxiliar_tga_filepath, auxiliar_black_tga_filepath, center_filename]
    for trash_file in trash_files:
        remove(trash_file)

    # Restore the environment variable to not cause problem in possible future uses of VMD
    environ['VMDSCRSIZE'] = VMDSCRSIZE_backup

    # Return the camera rotation, translation and zoom values we just used to get the picture
    return {
        'angle': angle,
        'angle2': angle2,
        'y_axis_difference_vector': y_axis_difference_vector,
        'x_axis_difference_vector': x_axis_difference_vector,
        'scale': scale
    }


def transparent_from_backgrounds(over_white: Image.Image, over_black: Image.Image) -> Image.Image:
    """Get the image with a transparent background from the same image rendered over white and over black.
    A solid pixel looks the same over both backgrounds, while a background pixel goes from white to black.
    Thus the difference between both images tells how transparent every pixel is.
    This keeps white parts of the molecule and makes the fog of distant atoms transparent.
    """
    white = np.asarray(over_white.convert('RGB')).astype(float) / 255
    black = np.asarray(over_black.convert('RGB')).astype(float) / 255
    alpha = np.clip(1 - (white - black).mean(axis=2), 0, 1)
    # Over black, the pixel color is its own color times its opacity
    color = np.clip(black / np.maximum(alpha, 1e-6)[..., None], 0, 1)
    rgba = np.concatenate([color, alpha[..., None]], axis=2)
    return Image.fromarray((rgba * 255).round().astype(np.uint8), 'RGBA')


def tuple_to_vmd(point: tuple) -> str:
    """Write a tuple of numbers (point coordinates) as VMD expects these values: a string separated by spaces."""
    return str(point[0]) + ' ' + str(point[1]) + ' ' + str(point[2])


def rotate_vector(vector: tuple, angle: float, axis: tuple) -> tuple:
    """Return the rotated vector.

    https://stackoverflow.com/questions/6802577/rotation-of-3d-vector
    """
    radians = math.radians(angle)
    axis = np.asarray(axis)
    axis = axis / math.sqrt(np.dot(axis, axis))
    a = math.cos(radians / 2.0)
    b, c, d = -axis * math.sin(radians / 2.0)
    aa, bb, cc, dd = a * a, b * b, c * c, d * d
    bc, ad, ac, ab, bd, cd = b * c, a * d, a * c, a * b, b * d, c * d
    rotation_matrix = np.array([[aa + bb - cc - dd, 2 * (bc + ad), 2 * (bd - ac)],
        [2 * (bc - ad), aa + cc - bb - dd, 2 * (cd + ab)],
        [2 * (bd + ac), 2 * (cd - ab), aa + dd - bb - cc]])
    return np.dot(rotation_matrix, vector)


def calculate_distance(first_coordinates: tuple, second_coordinates: tuple, dimensions: list[str]) -> float:
    """Calculate the distance between two atoms."""
    squared_distances_sum = 0
    for dimension, i in {'x': 0, 'y': 1, 'z': 2}.items():
        if dimension not in dimensions:
            continue
        squared_distances_sum += (first_coordinates[i] - second_coordinates[i])**2
    return math.sqrt(squared_distances_sum)


def point_adds_vector(point: tuple, vector: tuple) -> tuple:
    """Generate a new point from a point and a vector."""
    return tuple([point[d] + vector[d] for d in range(3)])


def multiply_vector(vector: tuple, multiplier: float) -> tuple:
    """Multiply a vector by a number."""
    return tuple([vector[d] * multiplier for d in range(3)])
