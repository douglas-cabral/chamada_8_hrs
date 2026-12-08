'''
This script holds input dictionaries for several aircraft
which can be used as starting point for new designs.
'''

# GENERAL IMPORTS
import numpy as np
from .constants import ft2m, gravity, nm2m, lb2N

#=================================================

def standard_airplane(name):
    '''
    The standard parameters refer to the Fokker 100, but they could be redefined for
    any new aircraft.
    '''

    if name == 'fokker100':

        # This model was taken from measuring the 3D view from
        # https://www.icas.org/ICAS_ARCHIVE/ICAS1988/ICAS-88-1.6.2.pdf
        # Obert, E. The Aerodynamic Development of the Fokker 100
        
        inputs = {'type': 'transport', # Can be 'transport', 'fighter', or 'general'
                    
                  'S_w' : 93.5, # Wing area [m2] - From Obert's paper
                  'AR_w' : 8.32,  # Wing aspect ratio
                  'taper_w' : 0.25, # Wing taper ratio
                  'sweep_w' : 15.76*np.pi/180, # Wing sweep [rad]
                  'dihedral_w' : 3*np.pi/180, # Wing dihedral [rad]
                  'xr_w' : 13.38, # Longitudinal position of the wing (with respect to the fuselage nose) [m]
                  'zr_w' : -0.99, # Vertical position of the wing (with respect to the fuselage nose) [m]
                  'tcr_w' : 0.123, # t/c of the root section of the wing
                  'tct_w' : 0.096, # t/c of the tip section of the wing
                    
                  'Cht' : 0.976, # Horizontal tail volume coefficient
                  'Lc_h' : 4.23, # Non-dimensional lever of the horizontal tail (lever/wing_mac)
                  'AR_h' : 4.52, # HT aspect ratio
                  'taper_h' : 0.44, # HT taper ratio
                  'sweep_h' : 26*np.pi/180, # HT sweep [rad]
                  'dihedral_h' : 2*np.pi/180, # HT dihedral [rad]
                  'zr_h' : 4.76, # Vertical position of the HT [m]
                  'tcr_h' : 0.1, # t/c of the root section of the HT
                  'tct_h' : 0.1, # t/c of the tip section of the HT
                  'eta_h' : 1.0, # Dynamic pressure factor of the HT (0.9 for conventional tail or 1.0 for T-tail)
                    
                  'Cvt' : 0.068, # Vertical tail volume coefficient
                  'Lb_v' : 0.469, # Non-dimensional lever of the vertical tail (lever/wing_span)
                  'AR_v' : 1.03, # VT aspect ratio
                  'taper_v' : 0.73, # VT taper ratio
                  'sweep_v' : 39*np.pi/180, # VT sweep [rad]
                  'zr_v' : 1.39, # Vertical position of the VT [m]
                  'tcr_v' : 0.1, # t/c of the root section of the VT
                  'tct_v' : 0.1, # t/c of the tip section of the VT
                    
                  'L_f' : 31.6, # Fuselage length [m]
                  'D_f' : 3.28, # Fuselage diameter [m]
                    
                  'x_n' : 21.4, # Longitudinal position of the nacelle frontal face [m]
                  'y_n' : 3.01, # Lateral position of the nacelle centerline [m]
                  'z_n' : 0.45, # Vertical position of the nacelle centerline [m]
                  'L_n' : 4.91, # Nacelle length [m]
                  'D_n' : 1.69, # Nacelle diameter [m]
                    
                  'n_engines' : 2, # Number of engines
                  'n_engines_under_wing' : 0, # Number of engines installed under the wing
                  'engine' : {'model' : 'Howe turbofan', # Check engineTSFC function for options
                              #'model' : 'Raymer turbofan', # Check engineTSFC function for options
                              'BPR' : 3.04, # Engine bypass ratio
                              #'weight' : 1500*gravity, # Single engine weight [N] (Can also be omitted to let designTool estimate it)
                              'C_ref' : 0.70/3600, # Reference thrust-specific fuel consumption [1/s] (Can also be omitted to let designTool estimate it)
                              'altitude_ref': 35000*ft2m, # Altitude that corresponds to the given TSFC [m]
                              'Mach_ref': 0.73, # Mach that corresponds to the given TSFC
                              },
                    
                  'x_nlg' : 3.7, # Longitudinal position of the nose landing gear [m]
                  'x_mlg' : 17.4, # Longitudinal position of the main landing gear [m]
                  'y_mlg' : 2.47, # Lateral position of the main landing gear [m]
                  'z_lg' : -2.53, # Vertical position of the landing gear [m]
                  'x_tailstrike' : 23.4, # Longitudinal position of critical tailstrike point [m]
                  'z_tailstrike' : -1.54, # Vertical position of critical tailstrike point [m]
                    
                  'c_tank_c_w' : 0.4, # Fraction of the wing chord occupied by the fuel tank
                  'x_tank_c_w' : 0.2, # Fraction of the wing chord where fuel tank starts
                  'b_tank_b_w_start' : 0.0, # Fraction of the wing semi-span where fuel tank starts
                  'b_tank_b_w_end' : 0.95, # Fraction of the wing semi-span where fuel tank ends
                    
                  'clmax_w' : 1.8, # Maximum lift coefficient of wing airfoil
                  'k_korn' : 0.91, # Airfoil technology factor for Korn equation (wave drag)
        
                  'flap_type' : 'double slotted',  # Flap type
                  'c_flap_c_wing' : 0.30, # Fraction of the wing chord occupied by flaps
                  'b_flap_b_wing' : 0.60, # Fraction of the wing span occupied by flaps (including fuselage portion)
                    
                  'slat_type' : None, # Slat type
                  'c_slat_c_wing' : 0.0, # Fraction of the wing chord occupied by slats
                  'b_slat_b_wing' : 0.0, # Fraction of the wing span occupied by slats

                  'c_ail_c_wing' : 0.27, # Fraction of the wing chord occupied by aileron
                  'b_ail_b_wing' : 0.34, # Fraction of the wing span occupied by aileron
                    
                  'h_ground' : 35.0*ft2m, # Distance to the ground for ground effect computation [m]
                  'k_exc_drag' : 0.03, # Excrescence drag factor

                  'winglet' : False, # Add winglet
                    
                  'altitude_takeoff' : 0.0, # Altitude for takeoff computation [m] - From Obert's paper
                  'distance_takeoff' : 2050.0, # Required takeoff distance [m] - From Obert's paper
                  'deltaISA_takeoff' : 15.0, # Variation from ISA standard temperature [ºC] - From Obert's paper
                    
                  'altitude_landing' : 0.0, # Altitude for landing computation [m]
                  'distance_landing' : 1340.0, # Required landing distance [m]
                  'deltaISA_landing' : 0.0, # Variation from ISA standard temperature [ºC]
                  'MLW_frac' : 40100/43090, # Max Landing Weight / Max Takeoff Weight - From Obert's paper
                    
                  'altitude_cruise' : 35000*ft2m, # Cruise altitude for design mission [m] - From Obert's paper
                  'Mach_cruise' : 0.73, # Cruise Mach number for design mission - From Obert's paper
                  'range_cruise' : 1310*nm2m, # Cruise range for design mission [m] - From Obert's paper

                  'altitude_maxcruise' : 35000*ft2m, # Altitude for high-speed cruise [m]
                  'Mach_maxcruise' : 0.77, # Mach for high-speed cruise [m]
                    
                  'time_loiter' : 45*60, # Loiter time [s]
                  'altitude_loiter' : 1500*ft2m, # Loiter time [s] - DOI: 10.2514/6.2025-3572
                    
                  'altitude_altcruise' : 15000*ft2m, # Alternative cruise altitude [m] - based on: DOI: 10.2514/6.2025-3572
                  'Mach_altcruise' : 0.4, # Alternative cruise Mach number (limitation of 250 kts)
                  'range_altcruise' : 200*nm2m, # Alternative cruise range [m]
                    
                  'W_payload' : 107*91*gravity, # Payload weight for design mission [N]
                  'xcg_payload' : 21.60, # Longitudinal position of the Payload center of gravity [m]
                  'W_maxpayload' : 11242*gravity, # Maximum payload weight [N]
                    
                  'W_crew' : 5*91*gravity, # Crew weight [N]
                  'xcg_crew' : 2.5, # Longitudinal position of the Crew center of gravity [m]

                  'block_range' : 400*nm2m, # Block range [m]
                  'block_time' : (1.0 + 2*40/60)*3600, # Block time [s]
                  'n_captains' : 1, # Number of captains in flight
                  'n_copilots' : 1, # Number of copilots in flight
                    
                  'rho_fuel' : 804, # Fuel density kg/m3 (This is Jet A-1)

                  'W0_guess' : 40000*gravity # Guess for MTOW
                  }

    elif name == 'my_airplane':

        # NJ-0502. Valores ativos = DT atual (trapezio, naceles livres;
        # lab02_opt/reotimizacao_nacele_livre/resultados/final_design_dt.json).
        # E a aeronave do relatorio final, com a asa do Hype (asa_padrao/).
        # Valores comentados Lab 02 = otimizacao antiga (naceles fixas).
        # Demais linhas comentadas = configuracao de partida (PRJ-22).

        inputs = {'type': 'transport', # Can be 'transport', 'fighter', or 'general'
                    
                    # 'S_w' : 395.24, # Wing area [m2] (PRJ-22)
                    # 'S_w' : 386.47778034173234, # Wing area [m2] (Lab 02)
                    'S_w' : 382.934074099816, # Wing area [m2] (DT atual)
                    # 'AR_w' : 9.26,  # Wing aspect ratio (PRJ-22)
                    # 'AR_w' : 10.644470574284451,  # Wing aspect ratio (Lab 02)
                    'AR_w' : 10.5901712776992,  # Wing aspect ratio (DT atual)
                    'taper_w' : 0.2, # Wing taper ratio
                    # 'sweep_w' : 33*np.pi/180, # Wing sweep [rad] (PRJ-22)
                    # 'sweep_w' : 35.38134616107342*np.pi/180, # Wing sweep [rad] (Lab 02)
                    'sweep_w' : 35.197821997569214*np.pi/180, # Wing sweep [rad] (DT atual)
                    'dihedral_w' : 4.5*np.pi/180, # Wing dihedral [rad]
                    # 'xr_w' : 19.8, # Longitudinal position of the wing (with respect to the fuselage nose) [m] (PRJ-22)
                    # 'xr_w' : 18.553808618756847, # Longitudinal position of the wing (with respect to the fuselage nose) [m] (Lab 02)
                    'xr_w' : 17.854489660296384, # Longitudinal position of the wing (with respect to the fuselage nose) [m] (DT atual)
                    'zr_w' : -1.04, # Vertical position of the wing (with respect to the fuselage nose) [m]
                    'tcr_w' : 0.16, # t/c of the root section of the wing
                    'tct_w' : 0.08, # t/c of the tip section of the wing
                    
                    # 'Cht' : 0.7, # Horizontal tail volume coefficient (PRJ-22)
                    'Cht' : 0.7, # Horizontal tail volume coefficient
                    # 'Lc_h' : 4.5, # Non-dimensional lever of the horizontal tail (lever/wing_mac) (PRJ-22)
                    # 'Lc_h' : 4.868589376933749, # Non-dimensional lever of the horizontal tail (lever/wing_mac) (Lab 02)
                    'Lc_h' : 5.002258239454384, # Non-dimensional lever of the horizontal tail (lever/wing_mac) (DT atual)
                    'AR_h' : 4.5, # HT aspect ratio
                    'taper_h' : 0.40, # HT taper ratio
                    'sweep_h' : 33.92*np.pi/180, # HT sweep [rad]
                    'dihedral_h' : 6.56*np.pi/180, # HT dihedral [rad]
                    'zr_h' : 2.22, # Vertical position of the HT [m]
                    'tcr_h' : 0.119, # t/c of the root section of the HT
                    'tct_h' : 0.09, # t/c of the tip section of the HT
                    'eta_h' : 0.9, # NSEI Dynamic pressure factor of the HT
                    
                    # 'Cvt' : 0.075, # Vertical tail volume coefficient (PRJ-22)
                    # 'Cvt' : 0.0652533576453312, # Vertical tail volume coefficient (Lab 02)
                    'Cvt' : 0.056300425980783206, # Vertical tail volume coefficient (DT atual)
                    # 'Lb_v' : 0.53, # Non-dimensional lever of the vertical tail (lever/wing_span) (PRJ-22)
                    # 'Lb_v' : 0.5099260081582092, # Non-dimensional lever of the vertical tail (lever/wing_span) (Lab 02)
                    'Lb_v' : 0.5301864128151047, # Non-dimensional lever of the vertical tail (lever/wing_span) (DT atual)
                    'AR_v' : 1.74, # VT aspect ratio
                    'taper_v' : 0.39, # VT taper ratio
                    'sweep_v' : 39.73*np.pi/180, # VT sweep [rad]
                    'zr_v' : 3.57, # Vertical position of the VT [m]
                    'tcr_v' : 0.114, # t/c of the root section of the VT
                    'tct_v' : 0.097, # t/c of the tip section of the VT
                    
                    'L_f' : 65.09, # Fuselage length [m]
                    'D_f' : 5.96, # Fuselage diameter [m]
                    
                    # 'x_n' : 24.3, # Longitudinal position of the nacelle frontal face [m] (Lab 02, naceles fixas)
                    'x_n' : 19.41619350200424, # Longitudinal position of the nacelle frontal face [m] (DT atual)
                    # 'y_n' : 11, # Lateral position of the nacelle centerline [m] (Lab 02, naceles fixas)
                    'y_n' : 9.92, # Lateral position of the nacelle centerline [m] (DT atual)
                    # 'z_n' : -2.9, # Vertical position of the nacelle centerline [m] (Lab 02, naceles fixas)
                    'z_n' : -2.9852790682997856, # Vertical position of the nacelle centerline [m] (DT atual)
                    'L_n' : 6.06, # Nacelle length [m]
                    'D_n' : 3.94, # Nacelle diameter [m]
                    
                    'n_engines' : 2, # Number of engines
                  'n_engines_under_wing' : 2, # Number of engines installed under the wing
                  'engine' : {'model' : 'Howe turbofan', # Check engineTSFC function for options
                              #'model' : 'Raymer turbofan', # Check engineTSFC function for options
                              'BPR' : 9.6, # Engine bypass ratio
                              # 'weight' : 7277*gravity, # Single engine weight [N] (Lab 02)
                              'weight' : 7279.485859085416*gravity, # Single engine weight [N] (DT atual)
                              'Tmax' : 1.04*84000*lb2N,
                              'C_ref' : 0.478/3600, # Reference thrust-specific fuel consumption [1/s] (Can also be omitted to let designTool estimate it)
                              'altitude_ref': 35000*ft2m, # Altitude that corresponds to the given TSFC [m]
                              'Mach_ref': 0.85, # Mach that corresponds to the given TSFC
                              },
                    
                    'x_nlg' : 4.6, # Longitudinal position of the nose landing gear [m]
                    # 'x_mlg' : 32.2, # Longitudinal position of the main landing gear [m] (PRJ-22)
                    # 'x_mlg' : 32.22633466487209, # Longitudinal position of the main landing gear [m] (Lab 02)
                    'x_mlg' : 31.46635412210544, # Longitudinal position of the main landing gear [m] (DT atual)
                    # 'y_mlg' : 5.6, # Lateral position of the main landing gear [m] (PRJ-22)
                    'y_mlg' : 6.95, # Lateral position of the main landing gear [m]
                    # 'z_lg' : -5.7, # Vertical position of the landing gear [m] (PRJ-22)
                    # 'z_lg' : -5.6731592928945105, # Vertical position of the landing gear [m] (Lab 02)
                    'z_lg' : -5.807164367397472, # Vertical position of the landing gear [m] (DT atual)
                    'x_tailstrike' : 47.5, # NSEI Longitudinal position of critical tailstrike point [m]
                    'z_tailstrike' : -2.98, # NSEI Vertical position of critical tailstrike point [m]
                    
                    # Tanque ajustado ao requisito de fracao da envergadura (<= 95%).
                    # Antes: c 0.40, x 0.20, fim em 0.98 da semi-envergadura.
                    # Ao encurtar para 0.95 o volume caia 0.92%; a corda do
                    # tanque passou de 40% para 40.38% (fim mantido em 60% da
                    # corda) e o tank_excess voltou a ~0 (+0.02%). W0 nao muda.
                    'c_tank_c_w' : 0.4038, # Fraction of the wing chord occupied by the fuel tank
                    'x_tank_c_w' : 0.1962, # Fraction of the wing chord where fuel tank starts
                    'b_tank_b_w_start' : 0.0, # NSEI Fraction of the wing semi-span where fuel tank starts
                    'b_tank_b_w_end' : 0.95, # Fraction of the wing semi-span where fuel tank ends
                    
                    # 'clmax_w' : 1.8, # NSEI Maximum lift coefficient of wing airfoil (Lab 02)
                    # clmax 2D do perfil do Lab 03 no XFOIL de decolagem.
                    # A asa do AVL vigente e outra: otim_au1_175 na raiz e
                    # otim_au1_225 por fora, washout -9 deg, incidencia
                    # 6,678 deg. A secao critica da essa asa CLmax = 1,320,
                    # acima do CLmax_clean de Raymer calculado com 1,773.
                    # Nao substituir 1,773 pelo clmax desses perfis: a
                    # formula usa um unico clmax e redimensionaria o aviao
                    # para uma asa que o AVL nao confirma. O diagrama V-n
                    # usa o 1,320 da asa, nao este 1,773.
                    'clmax_w' : 1.773, # NSEI Maximum lift coefficient of wing airfoil (DT atual)
                    'k_korn' : 0.94, # NSEI Airfoil technology factor for Korn equation (wave drag)
        
                    'flap_type' : 'double slotted',  # NSEI Flap type
                    # 'c_flap_c_wing' : 0.32, # NSEI Fraction of the wing chord occupied by flaps (Lab 02)
                    'c_flap_c_wing' : 0.28, # NSEI Fraction of the wing chord occupied by flaps (DT atual)
                    'b_flap_b_wing' : 0.66, # NSEI Fraction of the wing span occupied by flaps (including fuselage portion)
                    
                    'slat_type' : 'slat', # NSEI Slat type
                    'c_slat_c_wing' : 0.14, # NSEI Fraction of the wing chord occupied by slats
                    'b_slat_b_wing' : 0.90, # NSEI Fraction of the wing span occupied by slats

                    'c_ail_c_wing' : 0.30, # NSEI Fraction of the wing chord occupied by aileron
                    'b_ail_b_wing' : 0.32, # NSEI Fraction of the wing span occupied by aileron
                    
                    'h_ground' : 35.0*ft2m, # NSEI Distance to the ground for ground effect computation [m]
                    'k_exc_drag' : 0.03, # NSEI Excrescence drag factor

                    'winglet' : False, # Add winglet
                    
                    'altitude_takeoff' : 0.0, # Altitude for takeoff computation [m] - From Obert's paper
                    'distance_takeoff' : 2900, # Required takeoff distance [m] - From Obert's paper
                    'deltaISA_takeoff' : 0.0, # Variation from ISA standard temperature [ºC] - From Obert's paper
                    
                    'altitude_landing' : 0.0, # Altitude for landing computation [m]
                    'distance_landing' : 1990, # Required landing distance [m]
                    'deltaISA_landing' : 0.0, # Variation from ISA standard temperature [ºC]
                    'MLW_frac' : 207000/280000, # Max Landing Weight / Max Takeoff Weight - From Obert's paper
                    
                    'altitude_cruise' : 35000*ft2m, # Cruise altitude [m]
                    'Mach_cruise' : 0.85, # Cruise Mach number
                    'range_cruise' : 8000*nm2m, # Cruise range [m]

                    'altitude_maxcruise' : 30000*ft2m, # Altitude for high-speed cruise [m]
                    'Mach_maxcruise' : 0.9, # Mach for high-speed cruise [m]
                    
                    'time_loiter' : 45*60, # Loiter time [s]
                    'altitude_loiter' : 1500*ft2m, # Loiter time [s] - DOI: 10.2514/6.2025-3572
                    
                    'altitude_altcruise' : 7620, # Alternative cruise altitude [m]
                    'Mach_altcruise' : 0.78, # Alternative cruise Mach number
                    'range_altcruise' : 200*nm2m, # Alternative cruise range [m]
                    
                    'W_payload' : 32000*gravity, # Payload weight [N]
                    'xcg_payload' : 30.89026, # Longitudinal position of the Payload center of gravity [m]
                    
                    'W_crew' : 1700*gravity, # Crew weight [N]
                    'xcg_crew' : 32.55, # Longitudinal position of the Crew center of gravity [m]

                    'block_range' : 400*nm2m, # Block range [m]
                    'block_time' : (1.0 + 2*40/60)*3600, # Block time [s]
                    'n_captains' : 1, # Number of captains in flight
                    'n_copilots' : 2, # Number of copilots in flight
                    
                    'rho_fuel' : 804, # Fuel density kg/m3 (This is Jet A-1)

                    # 'W0_guess' : 3000000 # Guess for MTOW (PRJ-22)
                    # 'W0_guess' : 276276.3394172155*gravity # Guess for MTOW (Lab 02)
                    'W0_guess' : 276370.71677717514*gravity # Guess for MTOW (DT atual)
                    }

    airplane = {'inputs':inputs}

    return airplane