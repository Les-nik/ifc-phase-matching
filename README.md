# IFC phase matching

An interactive page for the reflection and refraction of spin waves by phase matching on isofrequency contours (IFCs)
of in-plane magnetised films with perpendicular magnetic anisotropy.

Click a contour to choose the incident wave. The page finds the reflected waves and, for a groove (the same medium on
both sides of the interface), the transmitted waves from the conservation of the wavevector component along the
interface. For each wave it gives the wavevector, the wavelength, the direction and magnitude of the group velocity and
the beam angle, and draws the waves in k-space and as rays at the interface. The contour is coloured by the cosine of the
angle between k and the group velocity: blue for forward waves, red for backward waves. Reflected waves are marked in
orange, transmitted waves in teal.

Online: https://les-nik.github.io/ifc-phase-matching/

## Use

- **In a browser, without installing anything:** open the link above.
- **Locally:** download `index.html` (or clone the repository) and open it in a browser. The page is one file with the
  data inside it, needs no server and works offline; only the Inter font comes from Google Fonts, and without a
  connection the browser uses a system font.
- **To share:** send `index.html`. The recipient gets the whole tool. Settings and the list of saved waves are kept by
  each browser separately (the online page, a local copy and a copy elsewhere do not share them).

What the page does:
- choose the incident wave by clicking a contour (the point moves onto the IFC) or by typing k;
- read k, cos(k, v_g), |v_g| and the contour (inner or outer) under the cursor;
- set the angle between the magnetisation M and the interface; view the plane with M fixed (k_x along M) or with the
  interface fixed, where the contour turns with M as when the in-plane field is rotated;
- show or hide the transmitted waves and the shading of f < f0;
- copy a text description of the result, or collect several cases in a list and copy them together.

## Models

- **CoFeB 20 nm, Q = 0.6, 250 mT (FEM).** Dispersion surface of the lowest spin-wave band from the finite-element
  method (COMSOL), 81 values of k up to 160 rad/um and 33 directions, from Ref. [1]. `data/fem20_250mT.json` holds
  f(k, theta) on a polar grid (k every 1 rad/um, 65 directions between the normal to M and M), sampled from a bicubic
  spline of the FEM data by `tools/make_fem_grid.py`, as float32 in base64; the page interpolates it with Catmull-Rom
  splines. Phase matching is done up to 158 rad/um (dotted circle in the plot).
- **Thin film (analytic).** Thickness-averaged dispersion of an in-plane magnetised film with perpendicular anisotropy,
  for any thickness d, quality factor Q and field; CoFeB parameters M_S = 1344 kA/m, A = 13.6 pJ/m,
  |gamma| = 176 rad GHz/T. It is valid for ultrathin films.

## Conventions

- k_x along M, k_y perpendicular to M, k in rad/um, f in GHz, v_g = 2 pi df/dk in km/s.
- The interface makes the angle psi with M. The chosen wave keeps its k; it is incident from the side opposite to its
  group velocity, and the normal n points to that side. k_par is the component along the interface, k_perp the
  component along n.
- The beam angle is the direction of v_g measured from the normal. It is positive when the beam moves sideways in the
  same direction as the incident beam, and negative for negative reflection or refraction.
- Names: r1 is the specular reflection, t1 the incident wave continued behind a groove, t_n the mirror image of r_n
  with respect to the interface where it exists; the other waves are numbered by beam angle.
- Rotating the field assumes that M follows it (uniform in-plane state) and that the dispersion depends only on the
  angle between k and M. The static field near the interface, which changes with this angle, is not included.

## Check

`node tests/test_core.js` prints the waves for reference cases; they agree with phase matching done in Python on the same
spline. At 9 GHz in the 20 nm film:
- normal incidence along the direction perpendicular to M: second reflected wave at 77.05 rad/um, backward;
- outer contour, k at 50.8 deg from the normal: one reflected beam at 53.7 deg;
- backward wave at k = (60.8, 55.5) rad/um: r1 at 53.2 deg, r2 at 63.2 deg (63.9 rad/um), r3 at -36.1 deg
  (127.4 rad/um);
- interface perpendicular to M, k parallel to M: r2 at 52.5 rad/um.

Thin film, 2 nm, Q = 1.2, 380 mT, 2 GHz, incidence at 25 deg: r2 at 26.7 rad/um and -55.3 deg.

## Files

| file | content |
|---|---|
| `index.html` | the page; built from `src/` and `data/` by `python build.py` |
| `src/core.js` | models, contours (marching squares), snapping onto the contour, phase matching |
| `src/app.js` | interface, plot, table, text to copy |
| `src/head.html`, `src/results.html` | layout |
| `data/fem20_250mT.json` | FEM surface on the polar grid |
| `tools/make_fem_grid.py` | makes the JSON grid from the COMSOL export (the export is not included) |
| `tests/test_core.js` | reference cases (Node.js) |

After editing a file in `src/`, run `python build.py` and commit the new `index.html` too.

## Reference

[1] N. Leśniewski, Y. Dadoenkova, F. F. L. Bentivegna, P. Gruszecki, Perpendicular magnetic anisotropy in thin films
enables extraordinary spin-wave phenomena: anti-Larmor precession, negative reflection and refraction, multireflection
and multirefraction, ACS Appl. Mater. Interfaces 18, 10539 (2026), https://doi.org/10.1021/acsami.5c21700

## License

MIT, see `LICENSE`.
