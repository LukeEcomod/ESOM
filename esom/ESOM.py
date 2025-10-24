"""
.. module: ESOM
.. moduleauthor:: Jari-Pekka Nousu

Soil organic matter decomposition module ESOM (Palviainen et al., 2024)
"""

import numpy as np
from scipy.interpolate import interp1d
from typing import Dict, List, Tuple

class ESOM(object):

    def __init__(self, params: Dict, initial_states: Dict) -> object:
        """
        Initializes ESOM

        Args:
            params (Dict)
            initial_states (Dict)
        Returns:
            self (object)
        """

        # derived parameters
        params['mu_k1'] = 0.092 * (params['lignin'] / params['nitrogen'])**-0.7396
        params['mu_k2'] = 0.0027 * (params['lignin'] / params['nitrogen'])**-0.3917
        params['mu_k3'] = 0.062 * (params['lignin'] / params['nitrogen'])**-0.3972 
        params['nu'] = np.clip(0,
                               0.701 * params['pH'] - 1.6018 - 0.038 * params['pH']**2, 
                               1) # pH Romul documentation Table 1

        # derived initial states
        initial_states['L_leaf'] = (params["h_humus"] * params["frac_L"] * 
                                    params["rho_humus"] * params["frac_leaf"])
        initial_states['L_wood'] = (params["h_humus"] * params["frac_L"] * 
                                    params["rho_humus"] * params["frac_woody"])
        initial_states['F_leaf'] = (params["h_humus"] * params["frac_F"] * 
                                    params["rho_humus"] * params["frac_leaf"])
        initial_states['F_wood'] = (params["h_humus"] * params["frac_F"] * 
                                    params["rho_humus"] * params["frac_woody"])
        initial_states['H'] = params["h_humus"] * params["frac_H"] * params["rho_humus"]

        # initial storage compartment vector B
        self.initial_B_vector(initial_states)

        # interpolation functions
        self.create_interpolation_functions()
        
        # parameters
        self.params = params

    def run_day(self, forc: dict) -> Dict:
        """
        Runs one day and updates storage compartment vector self.B

        Args:
            forc (dict): forcing
                L0_leaf (float): leafy litter input
                L0_wood (float): woody litter input
                t_air (float): air temperature [C]
                vwc_peat_n (float): relative water content with respect to field capacity [-]
                vfa_peat1 (float): volume fraction of air [-] 
                vfa_peat2 (float): volume fraction of air [-] 
                vfa_peat3 (float): volume fraction of air [-] 
                t_peat1 (float): temperature [C]
                t_peat2 (float): temperature [C]
                t_peat3 (float): temperature [C]

        Returns:
            B_out (np.ndarray): storage compartment vector
        """

        A = self.calculate_transition_matrix(forc)
        
        # updating the litter forcing in B vector
        self.B[0] = forc['L0_leaf']
        self.B[1] = forc['L0_wood']

        # matrix multiplication updates storage compartment vector
        self.B = A @ self.B
        
        B_out = {'L0_leaf': self.B[0],
                 'L0_wood': self.B[1],
                 'L_leaf': self.B[2],
                 'L_wood': self.B[3],
                 'F_leaf': self.B[4],
                 'F_wood': self.B[5],
                 'H': self.B[6],
                 'Peat1': self.B[7],
                 'Peat2': self.B[8],
                 'Peat3': self.B[9],
                 'out': self.B[10]}
        
        return B_out
    
    def calculate_transition_matrix(self, forc: dict) -> np.ndarray:
        """
        Calculates decomposition rates and forms the transition matrix A
        Args:
            forc (dict):

        Returns:
            A (np.ndarray): transition matrix
        """
        # decomposition rates kg kg-1 day-1
        k1 = ((0.002 + 0.00009 * self.params["ash"] + 0.003 * self.params["litterN"]) * 
              np.minimum(0.1754 * np.exp(0.0871 * forc["t_air"]), 1.0) * self.phi1236(forc["vwc_peat_n"]) * 
              self.params["nu"])

        k2 = (np.clip((0.00114 - 0.00028 * self.params["litterN"]) * 
                      self.t2(forc["t_air"]) * self.phi1236(forc["vwc_peat_n"]) * 
                      self.params["nu"], 0, 1))
        
        k3 = (np.clip((0.04 - 0.003 * self.params["litterN"]) * 
                      self.t3(forc["t_air"]) * self.phi1236(forc["vwc_peat_n"]), 0, 1))
        
        k4 = (0.005 * self.params["litterN"] * self.t4(forc["t_air"]) * 
              self.phi4(forc["vwc_peat_n"]))
        
        k5 = 0.007 * self.t5(forc["t_air"]) * self.phi5(forc["vwc_peat_n"])

        k6 = 0.0006 * self.t6(forc["t_peat1"]) * self.phi1236(forc["vwc_peat_n"])

        k7 = (0.00045 * self.t7(forc["t_peat1"]) * forc["vfa_peat1"] * 
              self.params["enable_peattop"])
        
        k8 = (0.0001 * self.t7(forc["t_peat2"]) * forc["vfa_peat2"] * 
              self.params["enable_peatmiddle"])
        
        k9 = (0.0001 * self.t7(forc["t_peat3"]) * forc["vfa_peat3"] * 
              self.params["enable_peatbottom"] * 0.1)

        A = np.zeros((11, 11))

        # Diagonal
        A[2, 2] = 1 - (self.params["C_modif"] * k1 + k3)
        A[3, 3] = 1 - (self.params["C_modif"] * k1 * self.params["mu_k1"] + 
                       k3 * self.params["mu_k3"])
        A[4, 4] = 1 - (self.params["C_modif"] * k2 + k4 + k5)
        A[5, 5] = 1 - (self.params["C_modif"] * k2 * self.params["mu_k2"] + 
                       k4 + k5)
        A[6, 6] = 1 - (self.params["C_modif"] * k6)
        A[7, 7] = 1 - (self.params["C_modif"] * k7)
        A[8, 8] = 1 - (self.params["C_modif"] * k8)
        A[9, 9] = 1 - (self.params["C_modif"] * k9)
        A[10, 10] = 1.0  # cumulative output

        # Subdiagonals
        A[6, 2] = k4 + k5
        A[10, 9] = self.params["C_modif"] * k9

        A[2, 0] = 1
        A[3, 1] = 1
        A[4, 2] = k3
        A[5, 3] = k3 * self.params["mu_k3"]
        A[6, 4] = k4 + k5
        A[10, 8] = self.params["C_modif"] * k8

        A[10, 7] = self.params["C_modif"] * k7
        A[10, 6] = self.params["C_modif"] * k6
        A[10, 5] = self.params["C_modif"] * k2 * self.params["mu_k2"]
        A[10, 4] = self.params["C_modif"] * k2
        A[10, 3] = self.params["C_modif"] * k1 * self.params["mu_k1"]
        A[10, 2] = self.params["C_modif"] * k1

        return A

    def create_interpolation_functions(self):
        """
        Creates interpolation functions
        """

        # Temperature functions
        self.t2 = interp1d(
            [-40.0, -5.0, -1.0, 25.0, 35.0, 60.0],
            [0.0, 0.0, 0.2, 1.53, 1.53, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.t3 = interp1d(
            [-40.0, -3.0, 0.0, 7.0, 60.0],
            [0.0, 0.0, 1.3, 1.3, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.t4 = interp1d(
            [-40.0, -5.0, 1.0, 20.0, 40.0, 80.0],
            [0.0, 0.0, 0.2, 1.0, 1.0, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.t5 = interp1d(
            [-40.0, -5.0, 1.0, 13.0, 25.0, 50.0],
            [0.0, 0.0, 0.2, 1.0, 1.0, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.t6 = interp1d(
            [-40.0, -5.0, 1.0, 27.5, 35.0, 60.0],
            [0.0, 0.0, 0.2, 1.95, 1.95, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.t7 = interp1d(
            [-40.0, -30.0, -20.0, -10.0, 0.0, 10.0, 20.0, 30.0, 40.0, 50.0],
            [0.03125, 0.0625, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 8.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )

        # Moisture functions
        # Description of Romul model Table 2
        self.phi1236 = interp1d(
            [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.417,
             1.333, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 4.0],
            [0.0, 0.004, 0.026, 0.074, 0.154, 0.271, 0.432, 0.64,
             0.899, 1.0, 1.0, 0.844, 0.508, 0.305, 0.184, 0.111,
             0.067, 0.04, 0.024, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.phi4 = interp1d(
            [0.0, 0.133, 1.333, 2.333, 4.0],
            [0.0, 1.0, 1.0, 0.0, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )
        self.phi5 = interp1d(
            [0.0, 0.067, 0.5, 2.333, 4.0, 10.0],
            [0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
            kind="linear", bounds_error=False, fill_value="extrapolate"
        )

    def initial_B_vector(self, initial_states) -> np.ndarray:
        """
        Constructs initial storage compartment vector B.
        """

        self.B = np.array([
            0.0,  # Fresh litter input (leaf)
            0.0,  # Fresh litter input (woody)
            initial_states["L_leaf"],
            initial_states["L_wood"],
            initial_states["F_leaf"],
            initial_states["F_wood"],
            initial_states["H"],
            initial_states["Peat1"],
            initial_states["Peat2"],
            initial_states["Peat3"],
            0.0,  # cumulative output
        ])