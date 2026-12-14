import numpy as np
from scipy.linalg import subspace_angles


def largest_principal_angle(V, U):
    """Largest angle in degrees, stable even for nearly identical subspaces."""
    angles = subspace_angles(V, U)
    if not angles.size:
        raise ValueError("Both subspaces must have positive rank")
    return float(np.degrees(angles[0]))
