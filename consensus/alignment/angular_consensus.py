"""
MODULE FOR ROTATION ANALYSIS USING QUATERION CONVERSIONS
This module provides a set of functions to:

1. Convert 3x3 rotation matrices into quaternions using a trace-based closed formula.
2. Reconstruct a rotation matrix from a quaternion.
3. Compute the angular difference between two rotations using quaternion dot products.
4. Measure error margins between rotation estimates.
5. Compute statistical metrics (mean and standard deviation) for angular errors.

The mathematical foundations follow standard SO(3) quaternion parametrization where:
    qw² + qx² + qy² + qz² = 1

Quaternion distance enables a stable and sign-invariant comparison of 3D orientations,
making this module particularly suitable for alignment consistency evaluation in
cryo-electron microscopy (cryo-EM) and cryo-tomography (cryo-ET).

"""
import numpy as np
import math 
import scipy
from scipy.stats import special_ortho_group



# Rotation matrix ? quaternion conversion utilities
def calculate_trace (R1):
    """
        Returns the trace of a 3×3 rotation matrix.
        Parameters:
            R1 (list or ndarray): 3×3 rotation matrix.
        Returns:
            float: trace(R1) = R00 + R11 + R22
        """
    return R1[0][0] + R1[1][1] + R1[2][2]

def calculate_qw (trace):
    """
        Computes the scalar component qw of the quaternion.
        Formula:
            qw = sqrt((1 + trace) / 4)
        Parameters:
            trace (float): Trace of a rotation matrix.
        Returns:
            float: qw
        """
    if trace<-1:
        trace = -1
    return math.sqrt((1 + trace) / 4)

def calculate_qx (R1, qw):
    """
        Computes quaternion component qx.
        Formula:
            qx = (R21 - R12) / (4 * qw)
        """
    return (R1[2][1] - R1[1][2]) / (4 * qw)

def calculate_qy (R1, qw):
    """
       Computes quaternion component qy.
       Formula:
           qy = (R02 - R20) / (4 * qw)
       """
    return (R1[0][2] - R1[2][0]) / (4 * qw)

def calculate_qz (R1, qw):
    """
        Computes quaternion component qz.
        Formula:
            qz = (R10 - R01) / (4 * qw)
        """
    return (R1[1][0] - R1[0][1]) / (4 * qw)

def calculate_trace2 (qx, qy, qz, qw):
    """
        Reconstructs the trace of a matrix from quaternion components.
        Checks consistency of matrix ? quaternion conversion.
        Formula:
            trace = 3 - 2*(qx² + qy² + qz²)
        """
    aux = 3 - 2*(qx**2 + qy**2 + qz**2)
    if 2*(qx**2 + qy**2 + qz**2)>3:
        print(aux)
    return aux

def quaternion_for_matrix(R1):
    """
        Converts a 3×3 rotation matrix into a quaternion (qw, qx, qy, qz).
        Parameters:
            R1 (list or ndarray): 3×3 rotation matrix.
        Returns:
            tuple: quaternion (qw, qx, qy, qz)
        """
    trace = calculate_trace(R1)
    qw = calculate_qw(trace)
    qx = calculate_qx(R1, qw)
    qy = calculate_qy(R1, qw)
    qz = calculate_qz(R1, qw)
    return (qw, qx, qy, qz)

# Quaternion ? rotation matrix conversion

def matrix_for_quaternion (vectorQ1):
    """
        Reconstructs a 3×3 rotation matrix from a quaternion.
        Parameters:
            vectorQ1 (tuple): (qw, qx, qy, qz)
        Returns:
            list: 3×3 rotation matrix
        """
    qw, qx, qy, qz = vectorQ1

    m00 = 1-(qy**2 + qz**2)
    m01 = 2*(qx*qy - qz*qw)
    m02 = 2*(qx*qz + qy*qw)
    m10 = 2*(qx*qy + qz*qw)
    m11 = 1-(qx**2 + qz**2)
    m12 = 2*(qy*qz - qx*qw)
    m20 = 2*(qx*qz - qy*qw)
    m21 = 2*(qy*qz + qx*qw)
    m22 = 1-(qx**2 + qy**2)
    M = [[m00, m01, m02], [m10, m11, m12], [m20, m21, m22]]
    return M

def checkTrace(trace, trace2):
    """
        Compares two trace values to validate quaternion ? matrix consistency.
        Returns:
            str: diagnostic message.
    """
    #Another option of code could be: return "Traces are equal" if trace == trace2 else "Traces are not equal"

    if (trace == trace2):
        message="Traces are equal"
        return message
    else:
         message="Traces are not equal"
    return message

# Quaternion comparison (dot product + angle)

def calculate_scalar(vectorQ1, vectorQ2):
    """
        Computes the normalized dot product between two quaternions.
        Equivalent to:
            scalar = cos(theta)
        Parameters:
            vectorQ1, vectorQ2 (tuple/list): quaternions.
        Returns:
            float: dot product normalized to [-1,1].
    """
    return np.dot(vectorQ1, vectorQ2) / (np.linalg.norm(vectorQ1) * np.linalg.norm(vectorQ2))

def calculate_angle(scalar):
    """
        Converts quaternion scalar value into an angular difference (degrees).
        Formula:
            angle = arccos(scalar) * (180/pi)
        Parameters:
            scalar (float): quaternion dot product.
        Returns:
            float: angle in degrees.
    """
    scalar = max(-1.0, min(1.0, scalar))
    return math.acos(scalar)*(180.0 / math.pi)

def margin_of_angle_error(angle1, angle2):
    """
        Computes the absolute deviation between two angles.
        Parameters:
            angle1 (float)
            angle2 (float)
        Returns:
            float: |angle1 - angle2|
     """
    return  abs(angle1 - angle2)

# Angular statistics

def mean_and_standardDesviation(angles):
    """
    Computes statistical metrics for a list of angles.
    Parameters:
        angles (list of float)
    Returns:
        tuple:
            - mean (float)
            - standard deviation (float)
            - ndarray of angles
    """
    angles = np.array(angles)
    mean_list = np.mean(angles)
    standard_desviation = np.std(angles)
    return mean_list, standard_desviation, angles

"""
ANGLE STADISTICS

Angle between two rotation matrices R1 and R2 (another way of doing it)
def angle_between_matrices(R1, R2):
    vectorQ1= quaternion_for_matrix(R1)
    vectorQ2= quaternion_for_matrix(R2)
    scalar= calculate_scalar(vectorQ1, vectorQ2)
    angule= calculate_angle(scalar)
    return angule
"""
'''
# Iterate  2 by 2 (0-0, 1-1, 2-2)
# Store error angles for batch evaluation
def angular_consensus(matrices1):
    angles_error1 = []
    for i in range(0, len(matrices1)):
        M1 = matrices1[i]
        M2 = matrices2[i]

        # Calculates the values with the functions
        vectorQ1 = quaternion_for_matrix(M1)
        vectorQ2 = quaternion_for_matrix(M2)
        scalar = calculate_scalar(vectorQ1, vectorQ2)
        angle = calculate_angle(scalar)

        # Saves the results
        angles_error1.append(abs(angle))

    mean, desviation, angles = mean_and_standardDesviation(angles_error1)


    print("Absolute error angles:", angles)
    print(f"Mean: {mean:.3f}°,  Standard desviation: {desviation:.3f}°")
'''
# Store error angles for batch evaluation
def angular_consensus(M1, M2, threshold):
    Mout = np.eye(4)
    doAgree = False
    # Calculates the values with the functions
    vectorQ1 = quaternion_for_matrix(M1)
    vectorQ2 = quaternion_for_matrix(M2)
    scalar = calculate_scalar(vectorQ1, vectorQ2)
    angle = calculate_angle(scalar)

    if angle<threshold:
        doAgree =True
        Mout = M1
    return doAgree, Mout
    
