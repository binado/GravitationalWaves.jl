"""Generate independent detector reference fixtures in reference/detectors.json.

Geometry, fixed-GMST response, delay, full complex projection, and GMST
references use plain NumPy/math and Astropy's IAU 1982 mean sidereal time with
UT1-UTC fixed to zero. Bilby is used only for separate interoperability
comparisons; LAL/lalsimulation imports are blocked before loading bilby so no
detector reference can silently fall back to LAL.
"""
from decimal import Decimal, ROUND_FLOOR, localcontext
from importlib.metadata import version
import json
import math
from pathlib import Path
import sys
import warnings

BLOCKED_LAL_MODULES = ("lal", "lalsimulation")


class _BlockLalImports:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split(".", 1)[0] in BLOCKED_LAL_MODULES:
            raise ImportError(
                f"{fullname} is blocked: detector fixture generation must not use LAL",
            )
        return None


def _assert_no_lal_modules():
    loaded = sorted(
        name
        for name in sys.modules
        if name.split(".", 1)[0] in BLOCKED_LAL_MODULES
    )
    if loaded:
        raise RuntimeError(f"LAL modules were imported during detector generation: {loaded}")


_assert_no_lal_modules()
sys.meta_path.insert(0, _BlockLalImports())

import numpy as np  # noqa: E402
from astropy.time import Time  # noqa: E402
from astropy.utils import iers  # noqa: E402
from erfa import ErfaWarning  # noqa: E402

# Fixtures must be reproducible without network access (IERS auto-download).
iers.conf.auto_download = False
from bilby.gw.detector import get_empty_interferometer  # noqa: E402

_assert_no_lal_modules()

OUT = Path(__file__).resolve().parent.parent / "reference" / "detectors.json"
TAU = math.tau
C_SI = 299792458.0
WGS84_A = 6378137.0
WGS84_INV_F = 298.257223563
J2000_GPS = 630763213.0  # 2000-01-01 12:00:00 UTC

# IERS Bulletin C leap seconds: GPS seconds of the inserted 23:59:60 UTC second
# effective 1981-07-01 through 2017-01-01. After the last entry GPS-UTC is 18 s.
LEAPS = [
    46828800,
    78364801,
    109900802,
    173059203,
    252028804,
    315187205,
    346723206,
    393984007,
    425520008,
    457056009,
    504489610,
    551750411,
    599184012,
    820108813,
    914803214,
    1025136015,
    1119744016,
    1167264017,
]

# Primary-source site parameters (radians, metres; azimuth clockwise from
# north, tilt above the local WGS-84 horizontal). Published survey lengths are
# carried as metadata; nominal design lengths are recorded separately for the
# upcoming WGS-84 built-in rewrite.
SITES = {
    "H1": dict(
        latitude=0.8107952638302022,
        longitude=-2.084056769166123,
        elevation=142.554,
        xarm_azimuth=5.65487724843714,
        yarm_azimuth=4.084080921642243,
        xarm_tilt=-6.195e-4,
        yarm_tilt=1.25e-5,
        arm_lengths=[3995.08418, 3995.04437],
        nominal_arm_lengths=[4000.0, 4000.0],
        provenance="LIGO-T980044-10 Tables 4/18; lengths LIGO-T060064-00",
    ),
    "L1": dict(
        latitude=0.533423135055784,
        longitude=-1.584309370782929,
        elevation=-6.574,
        xarm_azimuth=4.403177723455114,
        yarm_azimuth=2.8323813966602174,
        xarm_tilt=-3.121e-4,
        yarm_tilt=-6.107e-4,
        arm_lengths=[3995.15, 3995.15],
        nominal_arm_lengths=[4000.0, 4000.0],
        provenance="LIGO-T980044-10 Table 18; lengths LIGO-T060064-00",
    ),
    "V1": dict(
        latitude=0.7615118398425819,
        longitude=0.18333805212847526,
        elevation=51.884,
        xarm_azimuth=0.33916285222304987,
        yarm_azimuth=5.05155183260774,
        xarm_tilt=0.0,
        yarm_tilt=0.0,
        arm_lengths=[3000.0, 3000.0],
        nominal_arm_lengths=[3000.0, 3000.0],
        provenance=(
            "gr-qc/0008066 App. B (coordinates, azimuths, zero tilts); "
            "3 km nominal via LIGO-T970130-v4 App. D / VIR-065A-08"
        ),
    ),
    "K1": dict(
        latitude=0.6355068496899493,
        longitude=2.3964410153317584,
        elevation=414.181,
        xarm_azimuth=1.0541131546659037,
        yarm_azimuth=5.766505430436702,
        xarm_tilt=0.0031414,
        yarm_tilt=-0.003627,
        arm_lengths=[3026.507, 3023.222],
        nominal_arm_lengths=[3000.0, 3000.0],
        provenance=(
            "LIGO-T970130-v4 App. D, citing JGW-G1503824 (DocDB 3824 not "
            "publicly accessible; primary-source gap unresolved)"
        ),
    ),
}


def pair(values):
    return [[float(z.real), float(z.imag)] for z in values]


def wrap_to_pi(angle):
    return (angle + math.pi) % TAU - math.pi


def astropy_gmst(gps):
    """Wrapped Greenwich mean sidereal angle from Astropy's IAU 1982 model."""
    with warnings.catch_warnings():
        # ERFA warns for the supported 1980 and 2048 endpoints; the fixture
        # convention fixes GPS-UTC to 18 s after the last table entry.
        warnings.simplefilter("ignore", ErfaWarning)
        t = Time(gps, format="gps", scale="utc")
        t.delta_ut1_utc = 0.0
        return float(t.sidereal_time("mean", "greenwich", model="IAU1982").radian)


def independent_gmst(gps):
    """Plain-math IAU 1982 GMST: wrapped angle in [0, 2*pi) and full turns.

    GPS is converted to the same UTC civil convention used for the duplicated
    leap second (23:59:60 and the following 00:00:00 map to the same Julian
    day). Decimal arithmetic avoids losing the fractional second when forming
    the Julian date. The published IAU 1982 series is evaluated in seconds of
    sidereal time; ``turns`` is the floor of the unwrapped angle in revolutions
    relative to J2000.
    """
    whole = math.floor(gps)
    fraction = float(gps - whole)
    offset = sum(whole > leap for leap in LEAPS)
    utc = whole - offset
    day = math.floor(utc / 86400)
    seconds = utc - day * 86400
    with localcontext() as ctx:
        ctx.prec = 50
        jd = (
            Decimal("2444244.5")
            + Decimal(day)
            + (Decimal(seconds) + Decimal.from_float(fraction)) / Decimal(86400)
        )
        t = (jd - Decimal(2451545)) / Decimal(36525)
        gmst_seconds = (
            Decimal("67310.54841")
            + (Decimal(876600) * Decimal(3600) + Decimal("8640184.812866")) * t
            + Decimal("0.093104") * t * t
            - Decimal("6.2E-6") * t * t * t
        )
        turns = int((gmst_seconds / Decimal(86400)).to_integral_value(rounding=ROUND_FLOOR))
        remainder = gmst_seconds - Decimal(turns) * Decimal(86400)
    wrapped = float(remainder) * TAU / 86400.0
    return wrapped, turns


def gmst_references():
    epochs = [
        0.0,
        J2000_GPS - 86400.0,
        J2000_GPS - 1.0,
        J2000_GPS,
        J2000_GPS + 1.0,
        J2000_GPS + 86400.0,
        1126259462.123456,
        1400000000.25,
        2147483647.0,
    ]
    epochs += [t + delta for t in LEAPS for delta in (-1.25, -0.25, 0.0, 0.25, 1.0, 1.25)]
    entries = []
    max_wrapped_error = 0.0
    for gps in sorted(set(epochs)):
        wrapped = astropy_gmst(gps)
        independent_wrapped, turns = independent_gmst(gps)
        error = abs(wrap_to_pi(wrapped - independent_wrapped))
        max_wrapped_error = max(max_wrapped_error, error)
        if error > 1.0e-12:
            raise AssertionError(f"IAU1982 wrapped GMST mismatch at {gps}: {error}")
        # Independently verify the revolution count against the Astropy angle.
        astropy_turns = round(
            ((independent_wrapped + TAU * turns) - wrapped) / TAU,
        )
        if astropy_turns != turns:
            raise AssertionError(f"GMST turn mismatch at {gps}: {turns} vs {astropy_turns}")
        entries.append(
            dict(
                gps=float(gps),
                wrapped=wrapped,
                turns=turns,
                unwrapped=wrapped + TAU * turns,
            ),
        )
    by_gps = {entry["gps"]: entry for entry in entries}
    # Full-turn checks on both sides of J2000 and at the supported endpoints.
    if by_gps[J2000_GPS]["turns"] != 0:
        raise AssertionError("J2000 epoch must have zero full turns relative to J2000")
    if by_gps[J2000_GPS - 86400.0]["turns"] != -1:
        raise AssertionError("J2000 minus one day must have one negative full turn")
    if by_gps[J2000_GPS + 86400.0]["turns"] != 1:
        raise AssertionError("J2000 plus one day must have one positive full turn")
    if not (by_gps[0.0]["turns"] < 0 < by_gps[2147483647.0]["turns"]):
        raise AssertionError("Supported endpoints must lie on opposite sides of J2000")
    return entries, max_wrapped_error


def geodetic_geometry(latitude, longitude, elevation, xarm_azimuth, yarm_azimuth,
                      xarm_tilt, yarm_tilt):
    """Independent WGS-84 geodetic-to-Cartesian conversion."""
    e2 = (2.0 - 1.0 / WGS84_INV_F) / WGS84_INV_F
    slat, clat = math.sin(latitude), math.cos(latitude)
    slon, clon = math.sin(longitude), math.cos(longitude)
    radius = WGS84_A / math.sqrt(1.0 - e2 * slat * slat)
    vertex = np.array(
        [
            (radius + elevation) * clat * clon,
            (radius + elevation) * clat * slon,
            ((1.0 - e2) * radius + elevation) * slat,
        ],
    )
    north = np.array([-slat * clon, -slat * slon, clat])
    east = np.array([-slon, clon, 0.0])
    up = np.array([clat * clon, clat * slon, slat])

    def arm(azimuth, tilt):
        return (
            math.cos(tilt) * (math.cos(azimuth) * north + math.sin(azimuth) * east)
            + math.sin(tilt) * up
        )

    xarm = arm(xarm_azimuth, xarm_tilt)
    yarm = arm(yarm_azimuth, yarm_tilt)
    tensor = (np.outer(xarm, xarm) - np.outer(yarm, yarm)) / 2.0
    return vertex, xarm, yarm, tensor


def independent_antenna(ra, dec, psi, gmst, tensor):
    """Long-wavelength plus/cross response from independent wave-frame vectors."""
    theta = np.pi / 2.0 - dec
    phi = ra - gmst
    m = np.array([-np.sin(phi), np.cos(phi), 0.0])
    n = np.array(
        [
            -np.cos(theta) * np.cos(phi),
            -np.cos(theta) * np.sin(phi),
            np.sin(theta),
        ],
    )
    x_pol = -np.cos(psi) * m + np.sin(psi) * n
    y_pol = np.sin(psi) * m + np.cos(psi) * n
    plus = float(np.sum(tensor * (np.outer(x_pol, x_pol) - np.outer(y_pol, y_pol))))
    cross = float(np.sum(tensor * (np.outer(x_pol, y_pol) + np.outer(y_pol, x_pol))))
    return plus, cross


def independent_delay(ra, dec, gmst, vertex):
    sg, cg = math.sin(gmst - ra), math.cos(gmst - ra)
    sd, cd = math.sin(dec), math.cos(dec)
    direction = np.array([cd * cg, -cd * sg, sd])
    return float(-np.dot(vertex, direction) / C_SI)


def main():
    gmst, max_wrapped_error = gmst_references()
    data = dict(
        schema_version=1,
        generator="python/generate_detectors.py",
        versions={
            package: version(package)
            for package in (
                "astropy",
                "astropy-iers-data",
                "bilby",
                "bilby-cython",
                "numpy",
                "pyerfa",
            )
        },
        gmst=gmst,
        sites=[],
        geodetic=[],
        responses=[],
        projections=[],
    )

    for name, site in SITES.items():
        vertex, xarm, yarm, tensor = geodetic_geometry(
            site["latitude"],
            site["longitude"],
            site["elevation"],
            site["xarm_azimuth"],
            site["yarm_azimuth"],
            site["xarm_tilt"],
            site["yarm_tilt"],
        )
        entry = dict(
            name=name,
            latitude=site["latitude"],
            longitude=site["longitude"],
            elevation=site["elevation"],
            xarm_azimuth=site["xarm_azimuth"],
            yarm_azimuth=site["yarm_azimuth"],
            xarm_tilt=site["xarm_tilt"],
            yarm_tilt=site["yarm_tilt"],
            arm_lengths=site["arm_lengths"],
            nominal_arm_lengths=site["nominal_arm_lengths"],
            provenance=site["provenance"],
            vertex=vertex.tolist(),
            xarm=xarm.tolist(),
            yarm=yarm.tolist(),
            tensor=tensor.tolist(),
        )
        data["sites"].append(entry)

    for lat, lon, height, az, opening, tx, ty in (
        (0.0, 0.0, 0.0, 0.0, np.pi / 3, 0.0, 0.0),
        (0.6, -1.1, 50.0, 0.2, 1.1, 0.03, -0.02),
        (-1.2, 2.7, -30.0, 4.5, np.pi / 2, -0.001, 0.002),
    ):
        vertex, xarm, yarm, _ = geodetic_geometry(
            lat,
            lon,
            height,
            az,
            az + opening,
            tx,
            ty,
        )
        data["geodetic"].append(
            dict(
                latitude=lat,
                longitude=lon,
                elevation=height,
                xarm_azimuth=az,
                yarm_azimuth=az + opening,
                xarm_tilt=tx,
                yarm_tilt=ty,
                arm_lengths=[3000.0, 4000.0],
                vertex=vertex.tolist(),
                xarm=xarm.tolist(),
                yarm=yarm.tolist(),
            ),
        )

    rng = np.random.default_rng(749)
    geometry = {}
    for name, entry in zip(SITES, data["sites"]):
        vertex = np.array(entry["vertex"])
        tensor = np.array(entry["tensor"])
        geometry[name] = (vertex, tensor)
        for _ in range(16):
            ra = float(rng.uniform(0.0, TAU))
            dec = float(rng.uniform(-np.pi / 2.0, np.pi / 2.0))
            psi = float(rng.uniform(-4.0, 4.0))
            gmst_angle = float(rng.uniform(-10.0, 10.0))
            plus, cross = independent_antenna(ra, dec, psi, gmst_angle, tensor)
            delay = independent_delay(ra, dec, gmst_angle, vertex)
            data["responses"].append(
                dict(
                    name=name,
                    ra=ra,
                    dec=dec,
                    psi=psi,
                    gmst=gmst_angle,
                    plus=plus,
                    cross=cross,
                    delay=delay,
                ),
            )

    for name, entry in zip(SITES, data["sites"]):
        vertex, tensor = geometry[name]
        xarm = np.array(entry["xarm"])
        yarm = np.array(entry["yarm"])
        ifo = get_empty_interferometer(name)
        # Override all bilby geometry caches with identical independent geometry.
        ifo.geometry._x, ifo.geometry._y = xarm, yarm
        ifo.geometry._x_updated = ifo.geometry._y_updated = True
        ifo.geometry._vertex = vertex
        ifo.geometry._detector_tensor = tensor
        ifo.geometry._vertex_updated = True
        ifo.geometry._detector_tensor_updated = True
        np.testing.assert_array_equal(ifo.geometry.detector_tensor, tensor)
        np.testing.assert_array_equal(ifo.geometry.vertex, vertex)
        for grid in (list(12.5 + np.arange(5) * 23.0), list(np.arange(9) * 0.25)):
            f = np.array(grid)
            hp = rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))
            hc = rng.normal(size=len(f)) + 1j * rng.normal(size=len(f))
            sky = dict(ra=1.23, dec=-0.42, psi=0.71, geocent_time=1126259462.123456)
            for gmst_time in (sky["geocent_time"], sky["geocent_time"] + 1234.5):
                start = sky["geocent_time"] - 2.25
                antenna_time_gmst = astropy_gmst(gmst_time)
                delay_time_gmst = astropy_gmst(sky["geocent_time"])
                antenna = independent_antenna(
                    sky["ra"],
                    sky["dec"],
                    sky["psi"],
                    antenna_time_gmst,
                    tensor,
                )
                delay = independent_delay(
                    sky["ra"],
                    sky["dec"],
                    delay_time_gmst,
                    vertex,
                )
                # Raw projection uses destination reference_time = 0 and an
                # absolute start_time; gmst_time selects the antenna epoch.
                dt = (sky["geocent_time"] - start) + delay
                strain = (antenna[0] * hp + antenna[1] * hc) * np.exp(
                    -2j * np.pi * f * dt,
                )
                # Bilby interoperability values are recorded separately.
                ifo.strain_data.start_time = start
                ifo.reference_time = gmst_time
                bilby_strain = ifo.get_detector_response(
                    dict(plus=hp, cross=hc),
                    sky,
                    frequencies=f,
                )
                bilby_delay = float(
                    ifo.time_delay_from_geocenter(
                        sky["ra"],
                        sky["dec"],
                        sky["geocent_time"],
                    ),
                )
                data["projections"].append(
                    dict(
                        name=name,
                        f=grid,
                        plus=pair(hp),
                        cross=pair(hc),
                        sky=sky,
                        gmst_time=gmst_time,
                        start_time=start,
                        antenna=[float(antenna[0]), float(antenna[1])],
                        delay=delay,
                        strain=pair(strain),
                        bilby=dict(
                            strain=pair(bilby_strain),
                            delay=bilby_delay,
                        ),
                    ),
                )

    _assert_no_lal_modules()
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(json.dumps(data, indent=1) + "\n")
    print(
        f"wrote {OUT}: {len(data['gmst'])} gmst, {len(data['sites'])} sites, "
        f"{len(data['geodetic'])} geodetic, {len(data['responses'])} responses, "
        f"{len(data['projections'])} projections "
        f"(max wrapped GMST check error {max_wrapped_error:.3e} rad)",
    )


if __name__ == "__main__":
    main()
