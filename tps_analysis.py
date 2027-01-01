import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
import cv2
import matplotlib.patches as patches

plt.rcParams.update({
    "font.family": "times new roman",
    "mathtext.fontset": "cm",
    "font.size": 26,
    "axes.labelsize": 22,
    "axes.titlesize": 22,
    "axes.labelweight": "bold",
    "lines.linewidth": 2,
    "axes.linewidth": 1.5,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "xtick.major.width": 1.5,
    "ytick.major.width": 1.5,
    "legend.fontsize": 18,          # Font size inside the legend
    "legend.title_fontsize": 18,    # Font size of the legend title (if used)
    "legend.frameon": True,         # Enables the bounding box around legend
    "legend.edgecolor": "black",    # Color of the legend box border
    "legend.fancybox": False,       # False forces sharp square corners (academic style)
    #"xtick.direction": "in",
    #"ytick.direction": "in",
})

# Physical constants

e = 1.602176634e-19      # Coulomb
amu = 1.66053906660e-27  # kg

# --------------------
# Input obtained Raw TPS image

folder = #Specify the folder of the data
img = cv2.imread(folder + '#input Image name', cv2.IMREAD_UNCHANGED )#cv2.IMREAD_GRAYSCALE)

plt.figure(figsize=(8, 8))
plt.imshow(img,cmap="inferno") #extent=[x_mm.min(), x_mm.max(), y_mm.min(), y_mm.max()], )

# -----------------------------
# Ion class
# -----------------------------
class Ion:
    def __init__(self, name, mass_amu, charge_state):
        self.name = name
        self.m = mass_amu * amu
        self.Z = charge_state
        self.q = charge_state * e



# --------------------------------------------------------------
# Deflections due to non - uniform Electric and Magnetic fields
# --------------------------------------------------------------


def Deflections(ion,E_MeV,El,Bm,t_deg,l1,l2,l3,l4,le1,le2,le3,le4 ):

    # Energy in joules
    Ej = E_MeV * 1e6 * e
    # mass of the ion (Proton)
    mp = ion.m
    # Initial Velocity
    v0 = np.sqrt(2 * Ej / mp)


    # =================================================================
    # REGION I: z < l1 (Fields are fitted with straight line equation)
    # =================================================================

    # x1 = (1/6)*a1*z^3 + b1*z + c1
    # y1 = (1/6)*A1*z^3 + B1*z + C1

    # vx1 = v0*((1/2)*a1*z^2 + b1)
    # vy1 = v0*((1/2)*A1*z^2 + B1)

    c1 = 0
    C1 = 0

    a1 = -Bm / (mp * v0 * l1)
    A1 = El / (mp * v0**2 * le1)

    b1 = 0
    B1 = 0

    z = l1
    ze = le1

    x1_max = ((1/6) * a1 * z**3 + b1 * z + c1)

    y1_max = ((1/6) * A1 * ze**3 + B1 * ze + C1)

    vx1_max = v0 * ((1/2) * a1 * z**2 + b1)

    vy1_max = v0 * ((1/2) * A1 * ze**2 + B1)


    # ========================================================
    # REGION II: l1 < z < l2 (Fields are constant in this region)
    # ========================================================

    # x2 = (1/2)*a2*z^2 + b2*z + c2
    # y2 = (1/2)*A2*z^2 + B2*z + C2

    # vx2 = v0*(a2*z + b2)
    # vy2 = v0*(A2*z + B2)

    a2 = -Bm / (mp * v0)
    A2 = El / (mp * v0**2)

    b2 = (vx1_max / v0) - a2 * l1
    B2 = (vy1_max / v0) - A2 * le1

    c2 = (x1_max - ( (1/2) * a2 * l1**2 + b2 * l1 ))

    C2 = (y1_max - ( (1/2) * A2 * le1**2 + B2 * le1 ))

    z = l2
    ze = le2
    x2_max = ((1/2) * a2 * z**2 + b2 * z + c2)

    y2_max = ((1/2) * A2 * ze**2 + B2 * ze + C2)

    vx2_max = v0 * (a2 * z + b2)

    vy2_max = v0 * (A2 * ze + B2)


    # ========================================================================
    # REGION III: l2 < z < l3 (Fields are fitted with straight line equation)
    # ========================================================================

    # x3 = (1/6)*a3*z^3
    #    + (1/2)*b3*z^2
    #    + c3*z + d3

    # y3 = (1/6)*A3*z^3
    #    + (1/2)*B3*z^2
    #    + C3*z + D3

    # vx3 = v0*((1/2)*a3*z^2 + b3*z + c3)
    # vy3 = v0*((1/2)*A3*z^2 + B3*z + C3)

    a3 = Bm / (mp * v0 * (l3 - l2))

    A3 = -El / (mp * v0**2 * (le3 - le2))

    b3 = -Bm * l3 / (mp * v0 * (l3 - l2))

    B3 = El * le3 / (mp * v0**2 * (le3 - le2))

    c3 = (vx2_max / v0 - ((1/2) * a3 * l2**2 + b3 * l2))

    C3 = (vy2_max / v0 - ((1/2) * A3 * le2**2 + B3 * le2))

    d3 = (x2_max - ((1/6) * a3 * l2**3 + (1/2) * b3 * l2**2 + c3 * l2))

    D3 = (y2_max - ((1/6) * A3 * le2**3 + (1/2) * B3 * le2**2 + C3 * le2))

    z = l3
    ze = le3
    x3_max = ((1/6) * a3 * z**3 + (1/2) * b3 * z**2 + c3 * z + d3)

    y3_max = ((1/6) * A3 * ze**3 + (1/2) * B3 * ze**2 + C3 * ze + D3)

    vx3_max = v0 * ((1/2) * a3 * z**2 + b3 * z + c3)

    vy3_max = v0 * ((1/2) * A3 * ze**2 + B3 * ze + C3)


    # =======================================================================================
    # REGION IV: z > l3 (This is field free region different for Electric and Magnetic Field)
    # =======================================================================================

    t = (l4 - l3) / v0
    te = (le4 - le3) / v0

    x4 = vx3_max * t + x3_max
    y4 = vy3_max * te + y3_max


# ============================================================
# Convert deflection from meters to mm
# ============================================================

    x4 = x4 * 1e3 *(ion.q)
    y4 = y4 * 1e3* (ion.q)
    t = np.deg2rad(t_deg)
    x4r = x4*(np.cos(t)) - y4*(np.sin(t))
    y4r = x4*(np.sin(t)) + y4*(np.cos(t))


    return x4r, y4r
# -----------------------------
# Generate TPS curve
# -----------------------------
def generate_tps_curve(
    ion,
    E_MeV_array,
    El,
    Bm,
    t_deg,
    l1, l2, l3, l4,
    le1, le2, le3, le4
):

    X = []
    Y = []

    for E_val in E_MeV_array:

        x, y = Deflections(ion, E_val, El, Bm, t_deg, l1, l2, l3, l4, le1, le2, le3, le4)
        X.append(x)
        Y.append(y)

    return np.array(X), np.array(Y)

# -----------------------------
# MAIN
# -----------------------------
if __name__ == "__main__":

    # ===== Geometry (meters) Parameters found using fitting curves on COMSOL field profiles =====
    #l's for Magnetic field regions and le's for electric field region
    #A small rotation angle is given to the image
    l1 = 73.71139783847838e-3  # +  8.976595035293892       # l1 in meters
    l2 = l1 + 85.2996624572803e-3
    l3 = l2 + 64.6673694650026e-3
    l4 = l3 + 46.13820166247268e-3
    le1 = 9.700897083122939e-3
    le2 = le1 + 139.9375220677112e-3
    le3 = le2 + 20.361580849165847e-3
    le4 = le3 + 65e-3
    El  =  285886.754
    Bm  = - 0.19234619
    t_deg = 1.26691906

    # ===== Define Ions (Currently Only for Protons) =====
    ions = [
        Ion("H+", 1, 1),
    ]
    # =================================
    # ION-SPECIFIC SETTINGS (Defined in Document)
    # =================================
    ion_settings = {

        "H+": {"Emin": 0.73, "Emax": 6, "max_box_width": 8, "box_length": 5, "low_search_width": 30,"high_search_width": 3,
               "low_shift_limit": 20, "high_shift_limit": 1, "low_alpha": 0.8, "high_alpha": 0.3,"high_theory_pull": 1},
    }

    # ---------------------------------------------------------
    # Energy from magnetic deflections
    # ---------------------------------------------------------

    def energy_from_X(
            X_mm,
            ion,
            E_MeV_array,
            El,
            Bm,
            t_deg,
            l1, l2, l3, l4,
            le1, le2, le3, le4
    ):

        X_mm = np.asarray(X_mm)

        # -----------------------------------------------------
        # Generate theoretical X(E) curve
        # -----------------------------------------------------

        X_theory = []
        E_theory = []

        for E_val in E_MeV_array:
            X, Y = Deflections(ion, E_val, El, Bm, t_deg, l1, l2, l3, l4, le1, le2, le3, le4)
            X_theory.append(X)
            E_theory.append(E_val)
        X_theory = np.asarray(X_theory)
        E_theory = np.asarray(E_theory)

        # -----------------------------------------------------
        # Sort according to X
        # -----------------------------------------------------

        idx = np.argsort(X_theory)

        X_theory = X_theory[idx]
        E_theory = E_theory[idx]

        # -----------------------------------------------------
        # Remove duplicate X values if necessary
        # -----------------------------------------------------

        X_theory_unique, unique_idx = np.unique(X_theory,return_index=True)

        E_theory_unique = E_theory[unique_idx]

        # -----------------------------------------------------
        # Interpolate X -> Energy
        # -----------------------------------------------------

        E_result = np.interp(X_mm, X_theory_unique, E_theory_unique)

        return E_result

    # -----------------------------
    # Background subtraction from selected ROIs (Select from the MCP remaining area)
    # -----------------------------
    def subtract_roi_background(img, rois):
        """
        rois format:
        [(x1, y1, x2, y2), ...]
        """

        img_float = img.astype(np.float64)

        bg_values = []

        for x1, y1, x2, y2 in rois:
            roi = img_float[y1:y2, x1:x2]
            bg_values.append(roi.ravel())

        bg_values = np.concatenate(bg_values)
        bg_level = np.mean(bg_values)
        corrected = img_float - bg_level
        corrected[corrected < 0] = 0

        return corrected, bg_level

    y0, x0 = np.unravel_index(np.argmax(img), img.shape)
    print("Bright spot:", x0, y0)

    #------ Neutral Spot may not be the bright spot always so fix it ---------

    xc, yc = 1236, 1082             #Found by No field image

    pixel_size = 75 / 2248  # mm per pixel (Based on MCP size)
    height, width = img.shape

    x_pixels = np.arange(width)
    y_pixels = np.arange(height)

    # Shift origin to bright spot
    x_mm = (x_pixels - xc) * pixel_size
    y_mm = -(y_pixels - yc) * pixel_size
#Background box coordinates found by plotting the raw image
    background_rois = [
        (200, 900, 500, 1200),
        (1000, 1500, 1300, 1800),
        (1500, 1500, 1800, 1800),
        (1100, 400, 1400, 700),
    ]

    plt.figure(figsize=(8, 8))
    plt.imshow(img, extent=[x_mm.min(), x_mm.max(), y_mm.min(), y_mm.max()], cmap="inferno")
    #plt.xlim(-5, 40)
    #plt.ylim(-5, 20)
    plt.xticks(weight="bold")
    plt.yticks(weight="bold")
    plt.xlabel("B-field deflection (mm)")
    plt.ylabel("E-field deflection (mm)")

    for x1, y1, x2, y2 in background_rois:

        x1_mm = (x1 - xc) * pixel_size
        x2_mm = (x2 - xc) * pixel_size
        y1_mm = -(y1 - yc) * pixel_size
        y2_mm = -(y2 - yc) * pixel_size

        rect = patches.Rectangle((x1_mm, min(y1_mm, y2_mm)), x2_mm - x1_mm, abs(y2_mm - y1_mm), linewidth=1.5, edgecolor="yellow", facecolor="none" )
        plt.gca().add_patch(rect)

    plt.title("Background ROIs")
    plt.xticks(weight="bold")
    plt.yticks(weight="bold")
    plt.show()

    img, bg_level = subtract_roi_background(img,background_rois,)
    print("Subtracted background level:", bg_level)

    plt.figure(figsize=(8, 8))
    plt.imshow(img,extent=[x_mm.min(), x_mm.max(), y_mm.min(), y_mm.max()],cmap='inferno',)
    for ion in ions:
        settings = ion_settings[ion.name]
        E_MeV = np.linspace(settings["Emin"], settings["Emax"], 500)
        X, Y = generate_tps_curve(ion, E_MeV,El,Bm,t_deg,l1, l2, l3, l4,le1, le2, le3, le4)
    plt.plot(X, Y, ".", color="black")
    plt.xlabel("B-field deflection (mm)")
    #plt.xlim(-5, 40)
    #plt.ylim(-5, 20)
    plt.ylabel("E-field deflection (mm)")
    plt.title("Theoretically obtained parabola")
    #plt.legend()
    plt.xticks(weight="bold")
    plt.yticks(weight="bold")
    plt.show()


    def mm_to_pixel(X_mm, Y_mm, xc, yc, pixel_size):
        x_pix = X_mm / pixel_size + xc
        y_pix = yc - Y_mm / pixel_size
        return x_pix, y_pix

    def extract_counts_along_curve(img,X_th, Y_th, E_th,xc, yc, pixel_size, ion,settings, show_boxes=True):

        counts = []
        energies = []
        ridge_x = []
        ridge_y = []
        signal_boxes = []

        # ---------------------------------
        # parameters
        # ---------------------------------

        r_exclude = 20 #To exclude the noise from neutral Spot
        # detector-bin length
        # along parabola direction
        box_length = settings["box_length"]

        # =================================
        # MAIN LOOP
        # =================================
        prev_shift = 0
        current_center = prev_shift
        for i in range(len(X_th)):
            signal_vals = []
            X = X_th[i]
            Y = Y_th[i]
            E_val = E_th[i]
            Emin_track = settings["Emin"]
            Emax_track = settings["Emax"]

            low_energy_factor = (Emax_track - E_val) / (Emax_track - Emin_track)
            low_energy_factor = np.clip(low_energy_factor, 0, 1)
            track_factor = low_energy_factor

            free_track_below_factor = settings.get("free_track_below_factor", None)

            if free_track_below_factor is not None:
                if track_factor < free_track_below_factor:
                    track_factor = 0.0
            # ---------------------------------
            # detector position
            # ---------------------------------
            x_pix, y_pix = mm_to_pixel(X,Y,xc,yc,pixel_size)

            x_pix = float(x_pix)
            y_pix = float(y_pix)

            # ---------------------------------
            # remove neutral spot region
            # ---------------------------------
            r = np.sqrt((x_pix - xc) ** 2 + (y_pix - yc) ** 2 )

            if r < r_exclude:
                continue

            # ---------------------------------
            # tangent direction
            # ---------------------------------

            if i == 0:

                dX = X_th[i + 1] - X_th[i]
                dY = Y_th[i + 1] - Y_th[i]

            elif i == len(X_th) - 1:

                dX = X_th[i] - X_th[i - 1]
                dY = Y_th[i] - Y_th[i - 1]

            else:

                dX = X_th[i + 1] - X_th[i - 1]
                dY = Y_th[i + 1] - Y_th[i - 1]

            tnorm = np.sqrt(dX ** 2 + dY ** 2)

            tx = dX / tnorm
            ty = dY / tnorm

            # ---------------------------------
            # normal direction
            # ---------------------------------
            nx = -ty
            ny = tx

            # ---------------------------------
            # box width
            # perpendicular to parabola
            # ---------------------------------
            profile = []
            # ---------------------------------
            # continuity-guided search center
            # ---------------------------------

            x_search = x_pix + prev_shift * nx

            y_search = y_pix + prev_shift * ny

            search_width = int(round(settings["high_search_width"] +
                    low_energy_factor * (settings["low_search_width"] - settings["high_search_width"])))
            b_vals = np.arange(-search_width,search_width + 1)

            for b in b_vals:
                vals  = []
                for a in range(-box_length, box_length + 1):

                    x_p = int(x_search + a * tx + b * nx)

                    y_p = int(y_search + a * ty + b * ny)

                    if (
                            0 <= x_p < img.shape[1]
                            and
                            0 <= y_p < img.shape[0]
                    ):
                        vals.append(img[y_p, x_p])
                if len(vals) > 0:
                    vals = np.array(vals, dtype=np.float64)
                    profile.append(np.percentile(vals, 85))
                else:
                    profile.append(0)

            profile = np.array(profile)

            profile = profile - np.percentile(profile, 20)
            profile[profile < 0] = 0

            if len(profile) >= 5:
                profile = cv2.GaussianBlur(profile.reshape(-1, 1),(1, 5),0).ravel()

            # =====================================
            # Gaussian continuity prior
            # =====================================

            sigma_prior = max(2, search_width / 2)

            # Since x_search already includes prev_shift,
            # the next residual shift should be near 0.

            prior = np.exp(-(b_vals ** 2) /  (2 * sigma_prior ** 2))

            # -------------------------------------
            # probabilistic weighted profile
            # -------------------------------------

            weighted_profile = profile * prior

            # -------------------------------------
            # find weighted peak
            # -------------------------------------

            peak_idx = np.argmax(weighted_profile)

            # -------------------------------------
            # local centroid window
            # -------------------------------------

            window = 3
            i1 = max(0, peak_idx - window)
            i2 = min(len(weighted_profile), peak_idx + window + 1)

            local_b = b_vals[i1:i2]
            local_p = weighted_profile[i1:i2]

            # -------------------------------------
            # reject weak/noisy points
            # -------------------------------------

            threshold_local = (0.2 * np.max(local_p))
            mask = local_p > threshold_local
            local_b = local_b[mask]
            local_p = local_p[mask]

            if np.sum(local_p) <= 0:
                continue
            # ------------------------------------
            # probabilistic centroid
            # -------------------------------------
            if ion.name == "H+":
                shift = np.sum(local_b * local_p) / np.sum(local_p)
            else:
                shift = local_b[np.argmax(local_p)]


            alpha = (settings["high_alpha"] + track_factor * (settings["low_alpha"] - settings["high_alpha"]))

            max_shift = (settings["high_shift_limit"] + track_factor * (settings["low_shift_limit"] - settings["high_shift_limit"])           )

            theory_pull = settings["high_theory_pull"] * (1 - track_factor) ** 2

            raw_shift = prev_shift + alpha * shift

            total_shift = (1 - theory_pull) * raw_shift

            # ---------------------------------
            # continuity constraint
            # ---------------------------------

            max_box_width = settings["max_box_width"]

            total_shift = np.clip(total_shift, -max_shift, max_shift)
            total_shift = np.clip(total_shift, -max_shift, max_shift)


            max_step = max(0.5, max_shift / 4 )

            total_shift = np.clip(total_shift, prev_shift - max_step, prev_shift + max_step)

            threshold = 0.50 * np.max(profile)

            # ----- upper edge -----
            upper = peak_idx

            while ( upper < len(profile) - 1
                    and
                    profile[upper] > threshold
            ):
                upper += 1

            # ----- lower edge -----
            lower = peak_idx

            while ( lower > 0
                    and
                    profile[lower] > threshold
            ):
                lower -= 1

            # ---------------------------------
            # adaptive widths
            # ---------------------------------
            box_width_up = upper - peak_idx

            box_width_down = peak_idx - lower

            # minimum width safeguard
            box_width_up = max(box_width_up, 2)

            box_width_down = max(box_width_down, 2)

            box_width_up = min(box_width_up, max_box_width)
            box_width_down = min(box_width_down, max_box_width)
            # ---------------------------------
            # shift detector-bin center
            # toward actual signal ridge
            # ---------------------------------
            x_pix_shift = x_pix + total_shift * nx

            y_pix_shift = y_pix + total_shift * ny

            # =================================
            # SIGNAL BOX EXTRACTION
            # =================================
            for a in range(-box_length,box_length + 1):

                for b in range(-box_width_down, box_width_up + 1):

                    x_s = int(x_pix_shift + a * tx + b * nx)

                    y_s = int(y_pix_shift + a * ty + b * ny)

                    if (
                            0 <= x_s < img.shape[1]
                            and
                            0 <= y_s < img.shape[0]
                    ):
                        signal_vals.append(
                            img[y_s, x_s]
                        )

            # =================================
            # SIGNAL MEAN
            # Image background is already removed using selected ROIs.
            # =================================
            if len(signal_vals) == 0:
                continue

            signal = np.mean(signal_vals,dtype=np.float64)

            # =================================
            # COUNTS
            # =================================
            net = signal

            if net > 0:
                counts.append(net)
                energies.append(E_val)
                ridge_x.append(x_pix_shift)
                ridge_y.append(y_pix_shift)

            # ---------------------------------

            # ---------------------------------
            # continuity tracking
            # ---------------------------------
            prev_shift = total_shift
            # =================================
            # VISUALIZATION
            # =================================
            if show_boxes and i % 1 == 0:
                # -----------------------------
                # SIGNAL BOX CORNERS
                # -----------------------------
                signal_corners = []

                for sx, sy in [

                    (-box_length, -box_width_down),
                    (-box_length, box_width_up),
                    (box_length, box_width_up),
                    (box_length, -box_width_down),

                ]:
                    x_c = ( x_pix_shift + sx * tx + sy * nx )

                    y_c = ( y_pix_shift + sx * ty + sy * ny )

                    signal_corners.append([x_c, y_c]  )

                signal_boxes.append(signal_corners)
                # -----------------------------
                # -----------------------------
                # centers
                # -----------------------------
                # SEARCH WIDTH NORMAL LINE
                # -----------------------------

                x1 = x_pix - search_width * nx
                y1 = y_pix - search_width * ny

                x2 = x_pix + search_width * nx
                y2 = y_pix + search_width * ny

        # =================================
        # SHOW VISUALIZATION
        # =================================
        return (
            np.array(energies),
            np.array(counts),
            ridge_x,
            ridge_y,
            signal_boxes
        )

    # =================================
    # GLOBAL TPS FIGURE
    # =================================
    fig_tps, ax_tps = plt.subplots(
        figsize=(8, 8)
    )

    ax_tps.imshow(img, extent=[x_mm.min(), x_mm.max(), y_mm.min(), y_mm.max()], cmap='inferno')
    for ion in ions:
        # -----------------------------
        # ion-specific settings
        # -----------------------------
        settings = ion_settings[ion.name]

        Emin_theory = settings["Emin"]
        Emax_theory = settings["Emax"]

        # -----------------------------
        # ion-specific energy range
        # -----------------------------
        E_MeV = np.linspace(Emin_theory,Emax_theory,500)

        # -----------------------------
        # generate theoretical parabola
        # -----------------------------
        X, Y = generate_tps_curve(ion, E_MeV,El,Bm,t_deg,l1, l2, l3, l4,le1, le2, le3, le4)

        # -----------------------------
        # Sort theoretical parabola ONCE
        # -----------------------------

        idx = np.argsort(X)

        X = X[idx]
        Y = Y[idx]
        E_sorted = E_MeV[idx]

        # -----------------------------
        # Equally spaced detector bins
        # -----------------------------

        X_uniform = np.linspace(X.min(),X.max(),50)

        # -----------------------------
        # Corresponding theoretical Y
        # -----------------------------

        Y_uniform = np.interp(X_uniform,X,Y)

        # -----------------------------
        # Corresponding theoretical energy
        # -----------------------------

        E_th = np.interp(X_uniform,X,E_sorted)
        # -----------------------------
        # extraction
        # -----------------------------
        E_vals, counts, ridge_x, ridge_y, signal_boxes = extract_counts_along_curve(
            img,X_uniform,Y_uniform,E_th,xc,yc,pixel_size,ion,settings, show_boxes=True)

        ion_colors = {
            "H+": "white",
        }
        # ---------------------------------
        # plot signal boxes
        # ---------------------------------
        for corners in signal_boxes:

            corners_mm = []

            for x_pix, y_pix in corners:
                x_box_mm = (x_pix - xc) * pixel_size
                y_box_mm = -(y_pix - yc) * pixel_size
                corners_mm.append([x_box_mm, y_box_mm])

            poly = patches.Polygon(corners_mm, closed=True, fill=False, edgecolor=ion_colors[ion.name], linewidth=0.8 )

            ax_tps.add_patch(poly)

        # ridge line
        # ---------------------------------
        ridge_x_mm = (np.array(ridge_x) - xc) * pixel_size
        ridge_y_mm = -(np.array(ridge_y) - yc) * pixel_size

        ax_tps.plot( ridge_x_mm, ridge_y_mm, linewidth=1,  linestyle='--', color=ion_colors[ion.name], label="H+ Extracted Parabola" )
        ax_tps.plot(X, Y, linewidth=1.5, linestyle='--', color="red", label="H+ Theoretical Parabola")
        ax_tps.set_xlim(-5, 40)
        ax_tps.set_ylim(-5, 20)

        ax_tps.set_xlabel("B-field deflection (mm)")
        ax_tps.set_ylabel("E-field deflection (mm)")
        ax_tps.legend()
        ax_tps.legend(prop={"weight": "bold"})

        for label in ax_tps.get_xticklabels():
            label.set_weight("bold")

        for label in ax_tps.get_yticklabels():
            label.set_weight("bold")

        idx = np.argsort(E_vals)
        E_vals = E_vals[idx]
        counts = counts[idx]
        ridge_x_mm = ridge_x_mm[idx]
        ridge_y_mm = ridge_y_mm[idx]
        dE = np.gradient(E_vals)
        dE = np.where(dE <= 1e-6, 1e-6, dE)
        dNdE = counts / dE
        output_folder = #Specify the folder
        os.makedirs(output_folder, exist_ok=True)

        img_name = 
        base = os.path.splitext(img_name)[0]
        safe_ion_name = ion.name.replace("+", "plus").replace("-", "minus")

        results_df = pd.DataFrame({
            "Energy_MeV": E_vals,
            "Counts": counts,
            "dNdE": dNdE,
            "dE": dE,
            "Experimental X": ridge_x_mm,
            "Experimental Y": -ridge_y_mm,
        })

        results_df = results_df.sort_values("Energy_MeV",)

        #output_file = os.path.join(output_folder, f"{base}_{safe_ion_name}_spectrum.txt")

        #results_df.to_csv(output_file, sep="\t", index=False)

        print("Saved:", output_file)
        fig_spec, ax_spec = plt.subplots()

        ax_spec.semilogy(E_vals, dNdE)
        ax_spec.set_xlabel("Energy (MeV)")
        ax_spec.set_ylabel("dN/dE")
        ax_spec.set_title("Rear TPIS" + ion.name + " Spectrum")
        ax_spec.grid(True)

        fig_de, ax_de = plt.subplots()
        ax_de.plot(E_vals, dE)
        ax_de.set_xlabel("Energy (MeV)")
        ax_de.set_ylabel("Energy Bins")
        ax_de.set_title("E vs Energy Bins for" + ion.name)
        ax_de.grid(True)

    plt.show()
