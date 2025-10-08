import os
import numpy as np
import matplotlib.pyplot as plt
import ezdxf
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import json

try:
    from PIL import Image, ImageTk
    PIL_AVAILABLE = True
except ImportError:
    PIL_AVAILABLE = False

# --- Calculation Functions ---

def inv(alpha_rad):
    """Calculates the involute function (tan(a) - a)"""
    return np.tan(alpha_rad) - alpha_rad

def calculate_operating_pressure_angle(z1, z2, x1, x2, alpha_deg):
    """Calculates the operating pressure angle."""
    alpha_rad = np.deg2rad(alpha_deg)
    inv_alpha_w = inv(alpha_rad) + 2 * (x1 + x2) * np.tan(alpha_rad) / (z1 + z2)
    alpha_w = alpha_rad
    for _ in range(10):
        f = inv(alpha_w) - inv_alpha_w
        f_prime = np.tan(alpha_w)**2
        if abs(f_prime) < 1e-9: break
        alpha_w = alpha_w - f / f_prime
    return alpha_w

def calculate_contact_ratio(m, z1, z2, x1, x2, alpha_deg, a1=1.0):
    """Calculates the contact ratio for a pair of spur gears."""
    alpha_rad = np.deg2rad(alpha_deg)
    alpha_w_rad = calculate_operating_pressure_angle(z1, z2, x1, x2, alpha_deg)
    c = m * (z1 + z2) / 2 * (np.cos(alpha_rad) / np.cos(alpha_w_rad))
    rb1 = m * z1 * np.cos(alpha_rad) / 2
    rb2 = m * z2 * np.cos(alpha_rad) / 2
    ra1 = m * (z1 / 2 + a1 + x1)
    ra2 = m * (z2 / 2 + a1 + x2)
    val1 = ra1**2 - rb1**2
    val2 = ra2**2 - rb2**2
    if val1 < 0 or val2 < 0: return 0, c
    g_alpha = (np.sqrt(val1) + np.sqrt(val2)) - c * np.sin(alpha_w_rad)
    pb = m * np.pi * np.cos(alpha_rad)
    epsilon_alpha = g_alpha / pb
    return epsilon_alpha, c

def check_undercut(Z, ALPHA, X, A):
    if Z <= 0: return "Not applicable"
    alpha_rad = np.deg2rad(ALPHA)
    x_min = A - (Z / 2.0) * (np.sin(alpha_rad)**2)
    if X < x_min: return f"Warning: Risk of undercut (x < {x_min:.3f})"
    return "OK"

def Internal(Z,X,B,A,D,C,E):
    if Z < 0:
        Z, X, B = -Z, -X, -B
        A, D = D, A
        C, E = E, C
    return Z,X,B,A,D,C,E

def Parameters(M,Z,ALPHA,X,B,A,D,C,E):
    ALPHA_0 = np.deg2rad(ALPHA)
    ALPHA_M = np.pi/Z
    ALPHA_IS = ALPHA_0+np.pi/(2*Z)+B/(Z*np.cos(ALPHA_0))-(1+2*X/Z)*np.sin(ALPHA_0)/np.cos(ALPHA_0)
    THETA_IS = np.tan(ALPHA_0) + 2*(C*(1-np.sin(ALPHA_0))+X-D)/(Z*np.cos(ALPHA_0)*np.sin(ALPHA_0))
    sqrt_val_ie = ((Z+2*(X+A-E))/(Z*np.cos(ALPHA_0)))**2-1
    if sqrt_val_ie < 0: sqrt_val_ie = 0
    THETA_IE = 2*E/(Z*np.cos(ALPHA_0))+np.sqrt(sqrt_val_ie)
    sqrt_val_ae = ((Z+2*(X+A-E))/(Z*np.cos(ALPHA_0)))**2-1
    if sqrt_val_ae < 0: sqrt_val_ae = 0
    ALPHA_E = ALPHA_IS + THETA_IE - np.arctan(np.sqrt(sqrt_val_ae))
    if (ALPHA_E>ALPHA_M) and (ALPHA_M>ALPHA_IS+THETA_IE-np.arctan(THETA_IE)) :
        sqrt_val_e = (1/np.cos(ALPHA_IS+THETA_IE-ALPHA_M))**2-1
        if sqrt_val_e < 0: sqrt_val_e = 0
        E = (E/2)*np.cos(ALPHA_0)*(THETA_IE-np.sqrt(sqrt_val_e))
    P_ANGLE = 2*np.pi/Z
    ALIGN_ANGLE = np.pi/2-np.pi/Z
    return ALPHA_0,ALPHA_M,ALPHA_IS,THETA_IS,THETA_IE,ALPHA_E,E,P_ANGLE,ALIGN_ANGLE

def SymetryY(XX,YY):
    return XX[::-1], -YY[::-1]

def InvoluteCurve(M,Z,SEG_INVOLUTE,THETA_IS,THETA_IE,ALPHA_0,ALPHA_IS):
    THETA1 = np.linspace(THETA_IS,THETA_IE,SEG_INVOLUTE)
    X11 = (1/2)*M*Z*np.cos(ALPHA_0)*np.sqrt(1+THETA1**2)*np.cos(ALPHA_IS+THETA1-np.arctan(THETA1))
    Y11 = (1/2)*M*Z*np.cos(ALPHA_0)*np.sqrt(1+THETA1**2)*np.sin(ALPHA_IS+THETA1-np.arctan(THETA1))
    return X11,Y11,THETA1

def EdgeRoundCurve(M,E,X11,Y11,X_E,Y_E,X_E0,Y_E0,SEG_EDGE_R):
    THETA3_MIN = np.arctan2((Y11[-1]-Y_E0),(X11[-1]-X_E0))
    THETA3_MAX = np.arctan2((Y_E-Y_E0),(X_E-X_E0))
    THETA3 = np.linspace(THETA3_MIN,THETA3_MAX,SEG_EDGE_R)
    X21 = M*E*np.cos(THETA3) + X_E0
    Y21 = M*E*np.sin(THETA3) + Y_E0
    return X21,Y21,THETA3,THETA3_MIN,THETA3_MAX

def RootRoundCurve(M,Z,X,D,C,B,THETA_TE,ALPHA_TS,SEG_ROOT_R):
    THETA_T = np.linspace(0,THETA_TE,SEG_ROOT_R)
    denominator = M*D-M*X-M*C
    if (C!=0) and (denominator==0) :
        THETA_S = (np.pi/2)*np.ones(len(THETA_T))
    elif denominator!=0 :
        THETA_S = np.arctan((M*Z*THETA_T/2)/denominator)
    else:
        THETA_S = np.zeros(len(THETA_T))
    X31 = M*((Z/2+X-D+C)*np.cos(THETA_T+ALPHA_TS)+(Z/2)*THETA_T*np.sin(THETA_T+ALPHA_TS)-C*np.cos(THETA_S+THETA_T+ALPHA_TS))
    Y31 = M*((Z/2+X-D+C)*np.sin(THETA_T+ALPHA_TS)-(Z/2)*THETA_T*np.cos(THETA_T+ALPHA_TS)-C*np.sin(THETA_S+THETA_T+ALPHA_TS))
    return X31,Y31,THETA_T,THETA_S

def OuterArc(M,Z,X,A,ALPHA_E,ALPHA_M,SEG_OUTER):
    THETA6 = np.linspace(ALPHA_E,ALPHA_M,SEG_OUTER)
    X41 = M*(Z/2+A+X)*np.cos(THETA6)
    Y41 = M*(Z/2+A+X)*np.sin(THETA6)
    return X41,Y41,THETA6

def RootArc(M,Z,X,D,ALPHA_TS,SEG_ROOT):
    THETA7 = np.linspace(0,ALPHA_TS,SEG_ROOT)
    X51 = M*(Z/2-D+X)*np.cos(THETA7)
    Y51 = M*(Z/2-D+X)*np.sin(THETA7)
    return X51,Y51,THETA7

def CombineTooth(X11,Y11,X21,Y21,X31,Y31,X41,Y41,X51,Y51,X12,Y12,X22,Y22,X32,Y32,X42,Y42,X52,Y52):
    X1 = np.concatenate((X42[1:],X22[1:],X12[1:],X32[1:],X52[1:],X51,X31[1:],X11[1:],X21[1:],X41[1:]))
    Y1 = np.concatenate((Y42[1:],Y22[1:],Y12[1:],Y32[1:],Y52[1:],Y51,Y31[1:],Y11[1:],Y21[1:],Y41[1:]))
    return X1,Y1

def Transform(Xtemp,Ytemp,X_0,Y_0):
    return Xtemp + X_0, Ytemp + Y_0

def Rotation(Xtemp,Ytemp,ANGLE,i):
    XX = np.cos(ANGLE*i)*Xtemp - np.sin(ANGLE*i)*Ytemp
    YY = np.sin(ANGLE*i)*Xtemp + np.cos(ANGLE*i)*Ytemp
    return XX,YY

def Circle(DIA,SEG_CIRCLE):
    THETA0 = np.linspace(0.0,2*np.pi,SEG_CIRCLE)
    return DIA/2*np.sin(THETA0), DIA/2*np.cos(THETA0)

def generate_tooth_profile(M,Z,ALPHA,X,B,A,D,C,E,SEG_INVOLUTE,SEG_EDGE_R,SEG_ROOT_R,SEG_OUTER,SEG_ROOT):
    Z_calc, X_calc, B_calc, A_calc, D_calc, C_calc, E_calc = Internal(Z,X,B,A,D,C,E)
    ALPHA_0,ALPHA_M,ALPHA_IS,THETA_IS,THETA_IE,ALPHA_E,E_calc,P_ANGLE,ALIGN_ANGLE = Parameters(M,Z_calc,ALPHA,X_calc,B_calc,A_calc,D_calc,C_calc,E_calc)
    
    X11,Y11,_ = InvoluteCurve(M,Z_calc,SEG_INVOLUTE,THETA_IS,THETA_IE,ALPHA_0,ALPHA_IS)
    X12,Y12 = SymetryY(X11,Y11)
    X_E = M*((Z_calc/2)+X_calc+A_calc)*np.cos(ALPHA_E)
    Y_E = M*((Z_calc/2)+X_calc+A_calc)*np.sin(ALPHA_E)
    X_E0 = M*(Z_calc/2+X_calc+A_calc-E_calc)*np.cos(ALPHA_E)
    Y_E0 = M*(Z_calc/2+X_calc+A_calc-E_calc)*np.sin(ALPHA_E)
    X21,Y21,_,_,_ = EdgeRoundCurve(M,E_calc,X11,Y11,X_E,Y_E,X_E0,Y_E0,SEG_EDGE_R)
    X22,Y22 = SymetryY(X21,Y21)
    ALPHA_TS = (2*(C_calc*(1-np.sin(ALPHA_0))-D_calc)*np.sin(ALPHA_0)+B_calc)/(Z_calc*np.cos(ALPHA_0))-2*C_calc*np.cos(ALPHA_0)/Z_calc+np.pi/(2*Z_calc)
    THETA_TE = 2*C_calc*np.cos(ALPHA_0)/Z_calc - 2*(D_calc-X_calc-C_calc*(1-np.sin(ALPHA_0)))*np.cos(ALPHA_0)/(Z_calc*np.sin(ALPHA_0))
    X31,Y31,_,_ = RootRoundCurve(M,Z_calc,X_calc,D_calc,C_calc,B_calc,THETA_TE,ALPHA_TS,SEG_ROOT_R)
    X32,Y32 = SymetryY(X31,Y31)
    X41,Y41,_ = OuterArc(M,Z_calc,X_calc,A_calc,ALPHA_E,ALPHA_M,SEG_OUTER)
    X42,Y42 = SymetryY(X41,Y41)
    X51,Y51,_ = RootArc(M,Z_calc,X_calc,D_calc,ALPHA_TS,SEG_ROOT)
    X52,Y52 = SymetryY(X51,Y51)
    X_tooth,Y_tooth = CombineTooth(X11,Y11,X21,Y21,X31,Y31,X41,Y41,X51,Y51,X12,Y12,X22,Y22,X32,Y32,X42,Y42,X52,Y52)
    return X_tooth, Y_tooth, Z_calc, P_ANGLE, ALIGN_ANGLE

def SaveDXF_GearPair(working_dir, gear1_params, gear2_params, center_dist, X_0, Y_0):
    doc = ezdxf.new('R2000')
    msp = doc.modelspace()

    # Draw Gear 1
    X_tooth1, Y_tooth1, Z_calc1, P_ANGLE1, ALIGN_ANGLE1 = gear1_params
    X_rot1, Y_rot1 = Rotation(X_tooth1, Y_tooth1, ALIGN_ANGLE1, 1)
    for i in range(int(Z_calc1)):
        Xtemp, Ytemp = Rotation(X_rot1, Y_rot1, P_ANGLE1, i)
        Xtemp, Ytemp = Transform(Xtemp, Ytemp, X_0, Y_0)
        msp.add_lwpolyline(list(zip(Xtemp, Ytemp)), close=True, dxfattribs={'color': 5}) # Blue

    # Draw Gear 2
    X_tooth2, Y_tooth2, Z_calc2, P_ANGLE2, ALIGN_ANGLE2 = gear2_params
    initial_rotation2 = np.pi + (np.pi / Z_calc2)
    X_rot2, Y_rot2 = Rotation(X_tooth2, Y_tooth2, ALIGN_ANGLE2 + initial_rotation2, 1)
    for i in range(int(Z_calc2)):
        Xtemp, Ytemp = Rotation(X_rot2, Y_rot2, P_ANGLE2, i)
        Xtemp, Ytemp = Transform(Xtemp, Ytemp, X_0 + center_dist, Y_0)
        msp.add_lwpolyline(list(zip(Xtemp, Ytemp)), close=True, dxfattribs={'color': 1}) # Red
            
    Result = os.path.join(working_dir, f'Result_Gear_Pair.dxf')
    doc.saveas(Result)

def FGPG2_PLOT(working_dir, M,Z,ALPHA,X,B,A,D,C,E,X_0,Y_0,SEG_CIRCLE,SEG_INVOLUTE,SEG_EDGE_R,SEG_ROOT_R,SEG_OUTER,SEG_ROOT,SCALE, z2, x2):
    if 'DISPLAY' not in os.environ and 'XDG_SESSION_TYPE' not in os.environ:
        plt.switch_backend('Agg')
    fig = plt.figure(figsize=(8,8))
    ax = fig.add_subplot(111)
    ax.set_aspect('equal')
    ax.set_title('Fine Gear Profile Generator 2 - Gear Pair')
    ax.grid(True)

    contact_ratio, center_dist = calculate_contact_ratio(M, Z, z2, X, x2, ALPHA, A)
    
    X_tooth1, Y_tooth1, Z_calc1, P_ANGLE1, ALIGN_ANGLE1 = generate_tooth_profile(M,Z,ALPHA,X,B,A,D,C,E,SEG_INVOLUTE,SEG_EDGE_R,SEG_ROOT_R,SEG_OUTER,SEG_ROOT)
    X_rot1, Y_rot1 = Rotation(X_tooth1, Y_tooth1, ALIGN_ANGLE1, 1)

    X_tooth2, Y_tooth2, Z_calc2, P_ANGLE2, ALIGN_ANGLE2 = generate_tooth_profile(M,z2,ALPHA,x2,B,A,D,C,E,SEG_INVOLUTE,SEG_EDGE_R,SEG_ROOT_R,SEG_OUTER,SEG_ROOT)
    initial_rotation2 = np.pi + (np.pi / Z_calc2)
    X_rot2, Y_rot2 = Rotation(X_tooth2, Y_tooth2, ALIGN_ANGLE2 + initial_rotation2, 1)

    for i in range(int(Z_calc1)):
        Xtemp,Ytemp = Rotation(X_rot1, Y_rot1, P_ANGLE1, i)
        Xtemp,Ytemp = Transform(Xtemp,Ytemp,X_0,Y_0)
        ax.plot(Xtemp,Ytemp,'-',linewidth=1.5,color='blue')
    
    for i in range(int(Z_calc2)):
        Xtemp,Ytemp = Rotation(X_rot2, Y_rot2, P_ANGLE2, i)
        Xtemp,Ytemp = Transform(Xtemp,Ytemp,X_0 + center_dist, Y_0)
        ax.plot(Xtemp,Ytemp,'-',linewidth=1.5,color='red')
    
    ax.set_xlim(-M*Z/1.5, center_dist + M*z2/1.5)
    ax.set_ylim(-M*max(Z,z2)*1.2, M*max(Z,z2)*1.2)

    Result1 = os.path.join(working_dir, f'Result1.png')
    fig.savefig(Result1, dpi=100)
    plt.close(fig)

    SaveDXF_GearPair(working_dir, 
                     (X_tooth1, Y_tooth1, Z_calc1, P_ANGLE1, ALIGN_ANGLE1), 
                     (X_tooth2, Y_tooth2, Z_calc2, P_ANGLE2, ALIGN_ANGLE2),
                     center_dist, X_0, Y_0)

def run_headless():
    print("Running in headless mode.")
    params = {
        'M': 1.0, 'Z': 18, 'ALPHA': 20.0, 'X': 0.2, 'B': 0.05, 'A': 1.0, 
        'D': 1.25, 'C': 0.2, 'E': 0.1, 'X_0': 0.0, 'Y_0': 0.0, 
        'SEG_CIRCLE': 360, 'SEG_INVOLUTE': 15, 'SEG_EDGE_R': 15, 
        'SEG_ROOT_R': 15, 'SEG_OUTER': 5, 'SEG_ROOT': 5, 'SCALE': 0.7,
        'z2': 36, 'x2': 0.0
    }
    working_dir = './Result/'
    os.makedirs(working_dir, exist_ok=True)
    FGPG2_PLOT(working_dir, **params)
    print(f"Calculation complete. Files saved in {working_dir}")

class GearApp(tk.Tk):
    # ... (Full Tkinter App class as before, no changes needed in this step) ...
    def __init__(self):
        super().__init__()
        self.title("FGPG2 v2.1 - Gear Pair Designer")
        self.geometry("950x700")
        self.vars = {}
        self.current_image_path = "Result1.png"
        self.logo_image = None
        self.result_image = None
        main_frame = ttk.Frame(self, padding="10")
        main_frame.grid(row=0, column=0, sticky=(tk.W, tk.E, tk.N, tk.S))
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        left_frame = ttk.Frame(main_frame, padding="10")
        left_frame.grid(row=0, column=0, sticky="ns")
        right_frame = ttk.Frame(main_frame, padding="10")
        right_frame.grid(row=0, column=1, sticky="ns")
        main_frame.grid_columnconfigure(1, weight=1)
        self.create_spec_widgets(left_frame)
        self.create_mating_gear_widgets(left_frame)
        self.create_analysis_widgets(left_frame)
        self.create_graphics_widgets(left_frame)
        self.create_control_widgets(right_frame)

    def create_entry(self, parent, row, key, label, default_val, unit):
        ttk.Label(parent, text=f"{label} =").grid(row=row, column=0, sticky="w", pady=2)
        var = tk.StringVar(value=str(default_val))
        self.vars[key] = var
        ttk.Entry(parent, textvariable=var, width=10).grid(row=row, column=1, padx=5)
        ttk.Label(parent, text=unit).grid(row=row, column=2, sticky="w")

    def create_spec_widgets(self, parent):
        frame = ttk.LabelFrame(parent, text="1. Gear Spec (Gear 1)", padding="10")
        frame.grid(row=0, column=0, sticky="ew", pady=5)
        specs = [
            ("module_m", "Module, m", 1.0, "[mm], (>0)"),
            ("teeth_number_z", "Teeth Number, z1", 18, "[ea], (+/-)"),
            ("pressure_angle_alpha", "Pressure Angle, alpha", 20.0, "[deg]"),
            ("offset_factor_x", "Offset Factor, x1", 0.2, "(-1~+1)"),
            ("backlash_factor_b", "Backlash Factor, b", 0.05, "(0~1)"),
            ("addendum_factor_a", "Addendum Factor, a", 1.0, "(0~1)"),
            ("dedendum_factor_d", "Dedendum Factor, d", 1.25, "(0~1)"),
            ("hob_edge_radius_c", "Hob Edge Radius, c", 0.2, ""),
            ("tooth_edge_radius_e", "Tooth Edge Radius, e", 0.1, "")
        ]
        for i, (key, label, val, unit) in enumerate(specs):
            self.create_entry(frame, i, key, label, val, unit)

    def create_mating_gear_widgets(self, parent):
        frame = ttk.LabelFrame(parent, text="1.5. Mating Gear Spec (Gear 2)", padding="10")
        frame.grid(row=1, column=0, sticky="ew", pady=5)
        specs = [
            ("teeth_number_z2", "Teeth Number, z2", 36, "[ea]"),
            ("offset_factor_x2", "Offset Factor, x2", 0.0, ""),
        ]
        for i, (key, label, val, unit) in enumerate(specs):
            self.create_entry(frame, i, key, label, val, unit)

    def create_analysis_widgets(self, parent):
        frame = ttk.LabelFrame(parent, text="Analysis", padding="10")
        frame.grid(row=2, column=0, sticky="ew", pady=5)
        ttk.Label(frame, text="Contact Ratio:").grid(row=0, column=0, sticky="w")
        self.vars['contact_ratio'] = tk.StringVar(value="--")
        ttk.Label(frame, textvariable=self.vars['contact_ratio'], font=("TkDefaultFont", 10, "bold")).grid(row=0, column=1, sticky="w")
        ttk.Label(frame, text="Center Distance:").grid(row=1, column=0, sticky="w")
        self.vars['center_distance'] = tk.StringVar(value="--")
        ttk.Label(frame, textvariable=self.vars['center_distance']).grid(row=1, column=1, sticky="w")

    def create_graphics_widgets(self, parent):
        frame = ttk.LabelFrame(parent, text="2. Graphics & Misc.", padding="10")
        frame.grid(row=3, column=0, sticky="ew", pady=5)
        graphics = [
            ("x_0", "Center, x_0", 0.0, "[mm]"),
            ("y_0", "Center, y_0", 0.0, "[mm]"),
            ("seg_circle", "Seg, circle", 360, "[ea]"),
            ("seg_involute", "Seg, involute", 15, "[ea]"),
            ("seg_edge_r", "Seg, edge_r", 15, "[ea]"),
            ("seg_root_r", "Seg, root_r", 15, "[ea]"),
            ("seg_outer", "Seg, outer", 5, "[ea]"),
            ("seg_root", "Seg, root", 5, "[ea]"),
            ("scale", "Scale, one tooth", 0.7, "(0.1~1)")
        ]
        for i, (key, label, val, unit) in enumerate(graphics):
            self.create_entry(frame, i, key, label, val, unit)

    def create_control_widgets(self, parent):
        dir_frame = ttk.Frame(parent)
        dir_frame.grid(row=0, column=0, sticky="ew", pady=5)
        ttk.Label(dir_frame, text="Working Directory:").grid(row=0, column=0, sticky="w")
        self.vars['working_directory'] = tk.StringVar(value="./Result/")
        ttk.Entry(dir_frame, textvariable=self.vars['working_directory'], width=40).grid(row=0, column=1, sticky="ew", padx=5)
        ttk.Button(dir_frame, text="Browse...", command=self.browse_dir).grid(row=0, column=2)
        dir_frame.columnconfigure(1, weight=1)
        self.image_label = ttk.Label(parent, text="Image will be displayed here.")
        self.image_label.grid(row=1, column=0, pady=10, sticky="nsew")
        parent.rowconfigure(1, weight=1)
        self.load_logo_image()
        self.status_var = tk.StringVar(value="Hello")
        ttk.Label(parent, textvariable=self.status_var).grid(row=2, column=0, sticky="ew", pady=5)
        btn_frame = ttk.Frame(parent)
        btn_frame.grid(row=3, column=0, sticky="ew")
        ttk.Button(btn_frame, text="Load", command=self.load_params).pack(side="left", padx=5)
        ttk.Button(btn_frame, text="Run", command=self.run_calculation).pack(side="left", padx=5)
        ttk.Button(btn_frame, text="Toggle", command=self.toggle_image, state=tk.DISABLED).pack(side="left", padx=5)
        ttk.Button(btn_frame, text="Exit", command=self.quit).pack(side="left", padx=5)

    def load_logo_image(self):
        if not PIL_AVAILABLE:
            self.image_label.config(text="Pillow library not found. Image preview is disabled.")
            return
        try:
            logo_path = './FGPG2.png'
            if os.path.exists(logo_path):
                img = Image.open(logo_path)
                img.thumbnail((500, 500))
                self.logo_image = ImageTk.PhotoImage(img)
                self.image_label.config(image=self.logo_image)
        except Exception:
            self.status_var.set("Info: Logo not found.")
            
    def browse_dir(self):
        dir_name = filedialog.askdirectory()
        if dir_name:
            self.vars['working_directory'].set(dir_name)

    def get_params(self):
        try:
            params = {
                'M': float(self.vars['module_m'].get()), 'Z': int(self.vars['teeth_number_z'].get()),
                'ALPHA': float(self.vars['pressure_angle_alpha'].get()), 'X': float(self.vars['offset_factor_x'].get()),
                'B': float(self.vars['backlash_factor_b'].get()), 'A': float(self.vars['addendum_factor_a'].get()),
                'D': float(self.vars['dedendum_factor_d'].get()), 'C': float(self.vars['hob_edge_radius_c'].get()),
                'E': float(self.vars['tooth_edge_radius_e'].get()), 'X_0': float(self.vars['x_0'].get()),
                'Y_0': float(self.vars['y_0'].get()), 'SEG_CIRCLE': int(self.vars['seg_circle'].get()),
                'SEG_INVOLUTE': int(self.vars['seg_involute'].get()), 'SEG_EDGE_R': int(self.vars['seg_edge_r'].get()),
                'SEG_ROOT_R': int(self.vars['seg_root_r'].get()), 'SEG_OUTER': int(self.vars['seg_outer'].get()),
                'SEG_ROOT': int(self.vars['seg_root'].get()), 'SCALE': float(self.vars['scale'].get()),
                'z2': int(self.vars['teeth_number_z2'].get()), 'x2': float(self.vars['offset_factor_x2'].get())
            }
            return params
        except (ValueError, KeyError) as e:
            messagebox.showerror("Input Error", f"Invalid or missing input value for {e}")
            return None

    def run_calculation(self):
        params = self.get_params()
        if not params: return
        working_dir = self.vars['working_directory'].get()
        os.makedirs(working_dir, exist_ok=True)
        try:
            FGPG2_PLOT(working_dir, **params)
            self.save_params()
            undercut_status1 = check_undercut(params['Z'], params['ALPHA'], params['X'], params['A'])
            undercut_status2 = check_undercut(params['z2'], params['ALPHA'], params['x2'], params['A'])
            contact_ratio, center_dist = calculate_contact_ratio(params['M'], params['Z'], params['z2'], params['X'], params['x2'], params['ALPHA'], params['A'])
            self.vars['contact_ratio'].set(f"{contact_ratio:.4f}")
            self.vars['center_distance'].set(f"{center_dist:.4f} mm")
            self.status_var.set(f"Run: OK. G1 Undercut: {undercut_status1}. G2 Undercut: {undercut_status2}")
            self.current_image_path = "Result1.png"
            self.display_result_image()
        except Exception as e:
            messagebox.showerror("Calculation Error", f"An error occurred: {e}")
            self.status_var.set(f"Run: Failed. {e}")

    def display_result_image(self):
        if not PIL_AVAILABLE:
            self.status_var.set("Run: OK. Install Pillow (pip install Pillow) for image preview.")
            return
        try:
            working_dir = self.vars['working_directory'].get()
            img_path = os.path.join(working_dir, self.current_image_path)
            if os.path.exists(img_path):
                img = Image.open(img_path)
                img.thumbnail((500, 500))
                self.result_image = ImageTk.PhotoImage(img)
                self.image_label.config(image=self.result_image)
            else:
                self.status_var.set(f"Image not found: {img_path}")
        except Exception as e:
            self.status_var.set(f"Error displaying image: {e}")

    def toggle_image(self):
        messagebox.showinfo("Info", "Toggle image is not available for gear pair view.")
        
    def save_params(self):
        working_dir = self.vars['working_directory'].get()
        filepath = os.path.join(working_dir, 'Inputs.dat')
        data_to_save = {key: var.get() for key, var in self.vars.items()}
        try:
            with open(filepath, 'w') as f:
                json.dump(data_to_save, f, indent=4)
        except Exception as e:
            self.status_var.set(f"Error saving params: {e}")

    def load_params(self):
        working_dir = self.vars['working_directory'].get()
        filepath = os.path.join(working_dir, 'Inputs.dat')
        if os.path.exists(filepath):
            try:
                with open(filepath, 'r') as f:
                    loaded_data = json.load(f)
                for key, value in loaded_data.items():
                    if key in self.vars:
                        self.vars[key].set(value)
                self.status_var.set("Load: OK")
            except Exception as e:
                messagebox.showerror("Load Error", f"Failed to load parameters: {e}")
        else:
            messagebox.showwarning("Load Error", f"File not found: {filepath}")

def run_gui():
    try:
        app = GearApp()
        app.mainloop()
    except tk.TclError:
        print("Could not start GUI, likely because no display is available.")
        print("Falling back to headless mode.")
        run_headless()
    except ImportError:
        print("GUI could not start. PIL/Pillow library not found.")
        print("Please install it: python -m pip install Pillow")
        print("Falling back to headless mode.")
        run_headless()

if __name__ == '__main__':
    run_gui()
EOF