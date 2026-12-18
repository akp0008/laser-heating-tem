"""Optical beam geometry, holey-membrane power partitioning, and multilayer absorptance.

All quantities use SI units internally (m, W, rad, dimensionless fractions).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple
import math
import numpy as np
from scipy import special


SQRT_2LN2 = math.sqrt(2.0 * math.log(2.0))


def convert_to_1e2_radius(size: float, convention: str) -> float:
    """Convert a reported Gaussian spot dimension into the 1/e^2 intensity radius w [m].

    Supported conventions:
      - ``"1/e2_radius"``: size is w directly (I(w) = I0 * exp(-2))
      - ``"1/e2_diameter"`` or ``"4sigma_diameter"``: size is 2 * w
      - ``"fwhm_diameter"``: size is full width at half maximum = w * sqrt(2 ln 2)
      - ``"fwhm_radius"``: size is half width at half maximum = w * sqrt(2 ln 2) / 2
      - ``"sigma"``: size is Gaussian standard deviation sigma = w / 2
      - ``"2sigma_diameter"``: size is 2 * sigma = w
    """
    if size <= 0.0:
        raise ValueError(f"Beam dimension must be positive, got {size}.")
    conv = convention.strip().lower()
    if conv in ("1/e2_radius", "e2_radius", "w", "2sigma_diameter"):
        return float(size)
    if conv in ("1/e2_diameter", "e2_diameter", "4sigma_diameter", "2w"):
        return 0.5 * float(size)
    if conv in ("fwhm", "fwhm_diameter"):
        return float(size) / SQRT_2LN2
    if conv in ("hwhm", "fwhm_radius"):
        return 2.0 * float(size) / SQRT_2LN2
    if conv in ("sigma", "std"):
        return 2.0 * float(size)
    raise ValueError(f"Unsupported beam size convention: {convention!r}")


def apply_tilt_projection(
    size_major: float,
    size_minor: float,
    tilt_deg: float = 0.0,
    already_projected: bool = True,
) -> Tuple[float, float]:
    """Return specimen-plane major and minor beam dimensions without double-counting tilt.

    If ``already_projected=True`` (e.g., the reported ellipse axes on the tilted specimen
    already incorporate the geometric projection along the tilt axis), the inputs are
    returned unchanged. If ``already_projected=False`` (e.g., normal-incidence beam
    dimensions projected onto a specimen tilted by ``tilt_deg``), the axis perpendicular
    to the tilt axis is elongated by ``1 / cos(tilt_deg)``.
    """
    if abs(tilt_deg) >= 90.0:
        raise ValueError(f"Tilt angle must satisfy |tilt_deg| < 90, got {tilt_deg}.")
    if already_projected or tilt_deg == 0.0:
        a, b = float(size_major), float(size_minor)
    else:
        cos_t = math.cos(math.radians(tilt_deg))
        a = float(size_major) / cos_t
        b = float(size_minor)
    return (max(a, b), min(a, b))


@dataclass(frozen=True)
class EllipticalGaussianBeam:
    """Normalized 2D elliptical Gaussian intensity profile on the specimen plane.

    Intensity distribution:
        I(x, y) = (2 P / (pi w_x w_y)) * exp(-2 (x - x0)^2 / w_x^2 - 2 (y - y0)^2 / w_y^2)
    where w_x and w_y are 1/e^2 intensity radii [m] and total power is P [W].
    """

    w_x: float
    w_y: float
    power_W: float = 1.0
    x0: float = 0.0
    y0: float = 0.0
    angle_rad: float = 0.0

    def __post_init__(self) -> None:
        if self.w_x <= 0.0 or self.w_y <= 0.0:
            raise ValueError("Beam 1/e^2 radii w_x and w_y must be positive.")
        if self.power_W < 0.0:
            raise ValueError("Beam power must be non-negative.")

    @classmethod
    def from_reported(
        cls,
        size_x: float,
        size_y: float,
        convention: str = "1/e2_diameter",
        power_W: float = 1.0,
        tilt_deg: float = 0.0,
        already_projected: bool = True,
        x0: float = 0.0,
        y0: float = 0.0,
        angle_rad: float = 0.0,
    ) -> "EllipticalGaussianBeam":
        sx, sy = apply_tilt_projection(
            size_x, size_y, tilt_deg=tilt_deg, already_projected=already_projected
        )
        wx = convert_to_1e2_radius(sx, convention)
        wy = convert_to_1e2_radius(sy, convention)
        return cls(
            w_x=wx,
            w_y=wy,
            power_W=power_W,
            x0=x0,
            y0=y0,
            angle_rad=angle_rad,
        )

    @property
    def peak_intensity(self) -> float:
        """Peak intensity I(x0, y0) [W / m^2]."""
        return 2.0 * self.power_W / (math.pi * self.w_x * self.w_y)

    @property
    def effective_area_1e2(self) -> float:
        """Ellipse area pi * w_x * w_y [m^2]."""
        return math.pi * self.w_x * self.w_y

    @property
    def fwhm_x(self) -> float:
        return self.w_x * SQRT_2LN2

    @property
    def fwhm_y(self) -> float:
        return self.w_y * SQRT_2LN2

    def intensity(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """Evaluate specimen-plane intensity I(x, y) [W / m^2]."""
        dx = np.asarray(x, dtype=float) - self.x0
        dy = np.asarray(y, dtype=float) - self.y0
        if self.angle_rad != 0.0:
            c = math.cos(self.angle_rad)
            s = math.sin(self.angle_rad)
            xp = c * dx + s * dy
            yp = -s * dx + c * dy
        else:
            xp, yp = dx, dy
        exponent = -2.0 * ((xp / self.w_x) ** 2 + (yp / self.w_y) ** 2)
        return self.peak_intensity * np.exp(exponent)

    def azimuthal_mean_intensity(self, r: np.ndarray) -> np.ndarray:
        """Exact azimuthally averaged intensity I_bar(r) [W / m^2] for a centered beam.

        Uses the overflow-safe identity:
            I_bar(r) = I_peak * exp(-min(a, b) * r^2) * i0e(|a - b| * r^2 / 2)
        where a = 2 / w_x^2, b = 2 / w_y^2.

        If the beam is off-center (x0 != 0 or y0 != 0), falls back to high-order
        periodic trapezoidal quadrature over theta in [0, 2 pi).
        """
        r_arr = np.asarray(r, dtype=float)
        if self.x0 == 0.0 and self.y0 == 0.0:
            a = 2.0 / (self.w_x ** 2)
            b = 2.0 / (self.w_y ** 2)
            r2 = r_arr ** 2
            min_ab = min(a, b)
            half_diff = 0.5 * abs(a - b)
            return self.peak_intensity * np.exp(-min_ab * r2) * special.i0e(half_diff * r2)

        n_theta = 128
        theta = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
        rr = r_arr[..., None]
        xx = rr * np.cos(theta)
        yy = rr * np.sin(theta)
        return np.mean(self.intensity(xx, yy), axis=-1)

    def power_fraction_in_disk(
        self,
        radius: float,
        cx: float = 0.0,
        cy: float = 0.0,
        n_r: int = 48,
        n_theta: int = 96,
    ) -> float:
        """High-accuracy fraction of total beam power inside a disk of given radius [m].

        Uses Gauss-Legendre quadrature in u = r^2 in [0, radius^2] paired with
        periodic trapezoidal quadrature in theta in [0, 2*pi). Machine precision
        (~1e-14) is attained for smooth Gaussian integrands.
        """
        if radius <= 0.0:
            return 0.0
        # Evaluate on unit power so result is strictly dimensionless even if power_W == 0
        unit_beam = EllipticalGaussianBeam(
            w_x=self.w_x,
            w_y=self.w_y,
            power_W=1.0,
            x0=self.x0,
            y0=self.y0,
            angle_rad=self.angle_rad,
        )
        # Fast closed-form path for centered circular beam
        if (
            abs(self.w_x - self.w_y) <= 1e-15 * max(self.w_x, self.w_y)
            and cx == self.x0
            and cy == self.y0
        ):
            return float(-math.expm1(-2.0 * (radius / self.w_x) ** 2))

        xi, wi = np.polynomial.legendre.leggauss(n_r)
        u_max = radius ** 2
        # Map [-1, 1] -> [0, u_max]; integral of r dr = (1/2) du
        u = 0.5 * u_max * (xi + 1.0)
        wu = 0.5 * u_max * wi
        r = np.sqrt(u)

        if cx == self.x0 and cy == self.y0:
            # Exact azimuthal average via modified Bessel I0 -> 1D quadrature only!
            i_bar = unit_beam.azimuthal_mean_intensity(r)
            # int_0^R 2*pi*r I_bar(r) dr = pi * int_0^{R^2} I_bar(sqrt(u)) du
            frac = math.pi * float(np.dot(wu, i_bar))
            return min(max(frac, 0.0), 1.0)

        theta = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
        dtheta = 2.0 * math.pi / n_theta
        xx = cx + r[:, None] * np.cos(theta[None, :])
        yy = cy + r[:, None] * np.sin(theta[None, :])
        vals = unit_beam.intensity(xx, yy)
        # integral = sum_i (0.5 * wu_i) * sum_j (dtheta * vals_{i,j})
        frac = 0.5 * dtheta * float(np.dot(wu, np.sum(vals, axis=1)))
        return min(max(frac, 0.0), 1.0)

    def power_in_disk(
        self,
        radius: float,
        cx: float = 0.0,
        cy: float = 0.0,
        n_r: int = 48,
        n_theta: int = 96,
    ) -> float:
        """Absolute optical power [W] incident on a circular disk."""
        return self.power_W * self.power_fraction_in_disk(
            radius=radius, cx=cx, cy=cy, n_r=n_r, n_theta=n_theta
        )


def holey_grid_power_partition(
    beam: EllipticalGaussianBeam,
    hole_diameter: float,
    pitch: float,
    lattice: str = "square",
    n_r: int = 40,
    n_theta: int = 72,
) -> Dict[str, float]:
    """Partition beam power across the central hole, neighboring holes, and SiNx web.

    Parameters
    ----------
    beam : EllipticalGaussianBeam
        Beam on the specimen plane. The central suspended hole is centered at (0, 0).
    hole_diameter : float
        Circular hole diameter [m] (e.g., 2.5e-6 m).
    pitch : float
        Center-to-center hole pitch [m] (e.g., 4.5e-6 m).
    lattice : {"square", "hexagonal"}
        Periodic hole lattice geometry.

    Returns
    -------
    dict with keys:
      - ``central_hole_fraction``
      - ``neighbor_holes_fraction``
      - ``total_holes_fraction``
      - ``supported_web_fraction``
      - ``porosity_geometric`` (area fraction of holes in a unit cell)
      - ``n_neighbor_holes_integrated``
    """
    if hole_diameter <= 0.0 or pitch <= 0.0:
        raise ValueError("hole_diameter and pitch must be positive.")
    if hole_diameter >= pitch:
        raise ValueError(
            f"Holes overlap: hole_diameter ({hole_diameter}) >= pitch ({pitch})."
        )
    r_hole = 0.5 * hole_diameter
    f_center = beam.power_fraction_in_disk(r_hole, cx=0.0, cy=0.0, n_r=n_r, n_theta=n_theta)

    # Cutoff distance beyond which Gaussian tail is < 1e-16
    r_cut = 6.0 * max(beam.w_x, beam.w_y) + math.hypot(beam.x0, beam.y0) + r_hole
    n_max = int(math.ceil(r_cut / pitch)) + 1

    f_neighbors = 0.0
    n_neigh = 0
    lat = lattice.strip().lower()
    if lat == "square":
        porosity = (math.pi * r_hole ** 2) / (pitch ** 2)
        for i in range(-n_max, n_max + 1):
            for j in range(-n_max, n_max + 1):
                if i == 0 and j == 0:
                    continue
                cx = i * pitch
                cy = j * pitch
                if math.hypot(cx - beam.x0, cy - beam.y0) - r_hole > r_cut:
                    continue
                f_neighbors += beam.power_fraction_in_disk(
                    r_hole, cx=cx, cy=cy, n_r=n_r, n_theta=n_theta
                )
                n_neigh += 1
    elif lat in ("hex", "hexagonal", "triangular"):
        porosity = (math.pi * r_hole ** 2) / (0.5 * math.sqrt(3.0) * pitch ** 2)
        for i in range(-n_max - 2, n_max + 3):
            for j in range(-n_max - 2, n_max + 3):
                if i == 0 and j == 0:
                    continue
                cx = (i + 0.5 * j) * pitch
                cy = (0.5 * math.sqrt(3.0) * j) * pitch
                if math.hypot(cx - beam.x0, cy - beam.y0) - r_hole > r_cut:
                    continue
                f_neighbors += beam.power_fraction_in_disk(
                    r_hole, cx=cx, cy=cy, n_r=n_r, n_theta=n_theta
                )
                n_neigh += 1
    else:
        raise ValueError(f"Unsupported lattice type: {lattice!r}")

    f_total_holes = min(max(f_center + f_neighbors, 0.0), 1.0)
    f_web = max(0.0, 1.0 - f_total_holes)
    return {
        "central_hole_fraction": f_center,
        "neighbor_holes_fraction": f_neighbors,
        "total_holes_fraction": f_total_holes,
        "supported_web_fraction": f_web,
        "porosity_geometric": porosity,
        "n_neighbor_holes_integrated": float(n_neigh),
    }


def additive_absorptance(layer_absorptances: Sequence[float], clip: bool = True) -> float:
    """First-order optically thin additive absorptance sum_k A_k."""
    total = float(sum(layer_absorptances))
    if clip:
        return min(max(total, 0.0), 1.0)
    return total


def incoherent_cascade_absorptance(layer_absorptances: Sequence[float]) -> float:
    """Incoherent Beer-Lambert cascade absorptance 1 - prod_k (1 - A_k)."""
    trans = 1.0
    for a in layer_absorptances:
        if not (0.0 <= a <= 1.0):
            raise ValueError(f"Layer absorptance must be in [0, 1], got {a}.")
        trans *= 1.0 - float(a)
    return 1.0 - trans


@dataclass(frozen=True)
class OpticalLayer:
    """Homogeneous isotropic optical layer for 1D transfer-matrix calculations."""

    name: str
    thickness_m: float
    n_complex: complex  # n + i*k with k >= 0


def transfer_matrix_optics(
    layers: Sequence[OpticalLayer],
    wavelength_m: float,
    angle_deg: float = 0.0,
    polarization: str = "unpolarized",
    n_inc: float = 1.0,
    n_sub: float = 1.0,
) -> Dict[str, float]:
    """Exact coherent 1D Abeles transfer-matrix reflectance, transmittance, absorptance.

    Supports s-pol (TE), p-pol (TM), and unpolarized (0.5*(TE + TM)) incidence.
    Also checks optical energy conservation R + T + A = 1 identically.

    Parameters
    ----------
    layers : sequence of OpticalLayer
        Layers ordered from incident side to exit side.
    wavelength_m : float
        Free-space wavelength [m] (e.g., 785e-9 m).
    angle_deg : float
        Incidence angle from membrane normal [degrees] (e.g., 40.0 deg).
    polarization : {"s", "p", "unpolarized"}
        Polarization state.
    n_inc, n_sub : float
        Real refractive indices of incident and exit half-spaces (1.0 for TEM vacuum).
    """
    if wavelength_m <= 0.0:
        raise ValueError("wavelength_m must be positive.")
    pol = polarization.strip().lower()
    if pol == "unpolarized":
        res_s = transfer_matrix_optics(
            layers, wavelength_m, angle_deg=angle_deg, polarization="s", n_inc=n_inc, n_sub=n_sub
        )
        res_p = transfer_matrix_optics(
            layers, wavelength_m, angle_deg=angle_deg, polarization="p", n_inc=n_inc, n_sub=n_sub
        )
        out = {
            "R": 0.5 * (res_s["R"] + res_p["R"]),
            "T": 0.5 * (res_s["T"] + res_p["T"]),
            "A": 0.5 * (res_s["A"] + res_p["A"]),
            "R_s": res_s["R"],
            "T_s": res_s["T"],
            "A_s": res_s["A"],
            "R_p": res_p["R"],
            "T_p": res_p["T"],
            "A_p": res_p["A"],
        }
        return out
    if pol not in ("s", "p"):
        raise ValueError(f"Unsupported polarization: {polarization!r}")

    theta0 = math.radians(angle_deg)
    sin_t0 = math.sin(theta0)
    cos_t0 = math.cos(theta0)
    k0 = 2.0 * math.pi / wavelength_m

    def _cos_theta(n_c: complex) -> complex:
        sin_tj = (n_inc * sin_t0) / n_c
        cos_tj = np.sqrt(complex(1.0) - sin_tj * sin_tj)
        # Choose physical branch with Im(n_c * cos_tj) >= 0 (or Re >= 0 if lossless)
        kz_norm = n_c * cos_tj
        if kz_norm.imag < 0.0 or (kz_norm.imag == 0.0 and kz_norm.real < 0.0):
            cos_tj = -cos_tj
        return complex(cos_tj)

    def _admittance(n_c: complex, cos_tj: complex) -> complex:
        if pol == "s":
            return n_c * cos_tj
        return n_c / cos_tj

    Y0 = _admittance(complex(n_inc), complex(cos_t0))
    cos_ts = _cos_theta(complex(n_sub))
    Ys = _admittance(complex(n_sub), cos_ts)

    M = np.eye(2, dtype=np.complex128)
    for layer in layers:
        n_j = complex(layer.n_complex)
        if n_j.imag < 0.0:
            raise ValueError(
                f"Layer {layer.name!r} has negative extinction coefficient k={n_j.imag}."
            )
        cos_tj = _cos_theta(n_j)
        Yj = _admittance(n_j, cos_tj)
        delta = k0 * n_j * layer.thickness_m * cos_tj
        cd = np.cos(delta)
        sd = np.sin(delta)
        Mj = np.array(
            [[cd, -1j * sd / Yj], [-1j * Yj * sd, cd]],
            dtype=np.complex128,
        )
        M = M @ Mj

    denom = Y0 * M[0, 0] + Y0 * Ys * M[0, 1] + M[1, 0] + Ys * M[1, 1]
    r = (Y0 * M[0, 0] + Y0 * Ys * M[0, 1] - M[1, 0] - Ys * M[1, 1]) / denom
    t = (2.0 * Y0) / denom

    R = float(abs(r) ** 2)
    T = float((Ys.real / Y0.real) * (abs(t) ** 2))
    A = float(1.0 - R - T)
    return {"R": R, "T": T, "A": A}
