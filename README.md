# Thomson Parabola Spectrometer (TPS) Proton Spectrum Analysis

Version 1.0.0

This Python script reads a raw TPS detector (MCP) image, calculates where protons of each energy should land, follows the measured trace near that curve, and produces an energy spectrum (dN/dE vs. energy).

## The idea in simple terms

In a Thomson parabola spectrometer, ions pass through a magnetic field and an electric field.

* The **magnetic field** deflects them along X. The deflection is proportional to q / (m·v).
* The **electric field** deflects them along Y. The deflection is proportional to q / (m·v²).

Faster (higher energy) ions bend less, so they land close to the **neutral spot** (where undeflected neutrals and X-rays hit). Slower ions land farther away. All ions with the same charge-to-mass ratio fall on one parabola, and the position along it gives the energy.

## Algorithm

### 1. Load the image

The raw image is read with its original bit depth. A 2D (single channel) image is expected.

### 2. Subtract the background

Four rectangles on signal-free parts of the MCP are averaged. This one value is subtracted from every pixel, and negative results are set to zero.

![Background regions on the raw image](images/background_rois.png)

### 3. Calculate the theoretical parabola

Real fields do not start and stop sharply, so each field is described in four regions along the beam direction z. The region lengths come from straight-line fits to COMSOL field profiles.

|Region|Field|Path of the ion|
|-|-|-|
|I|Rises linearly|Cubic in z|
|II|Constant|Parabolic in z|
|III|Falls linearly to zero|Cubic in z|
|IV|No field (drift to detector)|Straight line|

![Electric field: COMSOL data and straight-line fit](images/electric_field_fit.png)

![Magnetic field: COMSOL data and straight-line fit](images/magnetic_field_fit.png)

**Field strengths are fitted values.** The region lengths follow the COMSOL profiles shown above. `El` and `Bm` were obtained by fitting the deflections against both COMSOL and experimental results. COMSOL gives the ideal design fields, while the fields in the experiment can differ. So `El` and `Bm` in the code (about 285.9 V/mm and 0.192 T) are not the same as the COMSOL plateau values (about 260 V/mm and 0.199 T). Check them again for a different setup or experimental campaign.

The position and velocity at the end of each region are the starting values for the next one. The magnetic lengths (`l1` to `l4`) and electric lengths (`le1` to `le4`) are separate. Each is the cumulative distance to the end of a region. Finally, the curve is rotated by a small angle (`t_deg`) to match the image.

The calculation is non-relativistic (v = √(2E/m)).

### 4. Convert between pixels and millimetres

The origin is the neutral spot (`xc`, `yc`), found from a no-field image. The pixel size is 75 mm / 2248 pixels.

### 5. Follow the measured trace

The theoretical curve is sampled at 50 points equally spaced in X. Starting at high energy (near the neutral spot) and moving to low energy, the script does the following at each point:

1. Looks along a line perpendicular to the curve.
2. Builds an intensity profile across that line (85th percentile along a short strip), removes the local baseline and smooths it.
3. Favours peaks close to the previous position, using a Gaussian weight.
4. Takes the weighted centre of the peak as the correction.
5. Limits how far and how quickly the correction can change.

At high energy the script stays on the theoretical curve. At low energy it searches more widely and follows the signal. Points within 20 pixels of the neutral spot are skipped.

![Theoretical and extracted proton parabola with signal boxes](images/extracted_parabola.png)

### 6. Measure the signal

A small box is placed on each tracked point. Its length is fixed and its width adapts to the trace. The **mean pixel value** in the box is recorded as `Counts`.

### 7. Build the spectrum

Each point takes the energy of the theoretical curve at that X position. Then:

   dN/dE = Counts / dE

where `dE` is the local energy spacing between points.

![Example proton spectrum](images/spectrum.png)

The first and last points lie at the chosen energy limits, where a box may be only partly on the trace. Treat them with caution.

## Parameters to check for your experiment

|Parameter|Value|Meaning|
|-|-|-|
|`l1`–`l4`, `le1`–`le4`|see code|Field region boundaries (m)|
|`El`|285886.754|Fitted electric field amplitude (V/m)|
|`Bm`|-0.19234619|Fitted magnetic field amplitude (T), sign sets direction|
|`t_deg`|1.26691906|Image rotation (degrees)|
|`xc`, `yc`|1236, 1082|Neutral spot (pixels)|
|`pixel_size`|75/2248|mm per pixel|
|`background_rois`|4 boxes|Background regions (x1, y1, x2, y2) in pixels|
|`Emin`, `Emax`|0.73, 6|Proton energy range (MeV)|
|`box_length`|5|Half-length of the box along the curve (pixels)|
|`max_box_width`|8|Maximum half-width on each side (pixels)|
|`low_search_width`, `high_search_width`|30, 3|Search half-width at low and high energy (pixels)|
|`low_shift_limit`, `high_shift_limit`|20, 1|Maximum correction (pixels)|
|`low_alpha`, `high_alpha`|0.8, 0.3|Fraction of a new correction that is applied|
|`high_theory_pull`|1|Strength of the pull to theory at high energy|

## Output

* Plots of the background regions, theoretical parabola, tracked trace with signal boxes, spectrum, and energy bin width.
* A tab-separated file (when saving is enabled) with `Energy_MeV`, `Counts`, `dNdE`, `dE`, `Experimental X`, `Experimental Y`.

## Known limitations (v1.0.0)

* **Relative spectrum only.** `Counts` is a mean pixel value, not a number of protons. There is no detector response or solid angle calibration.
* **Sign of saved Y.** `Experimental Y` is saved with the opposite sign to the Y axis in the plots.
* **Protons only.** Settings and plot labels are written for H+.
