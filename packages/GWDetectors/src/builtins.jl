# H1/L1/V1/K1 are constructed from the documented WGS-84 site parameters in
# README.md: H1/L1 from LIGO-T980044-10 (Tables 4/18), V1 from gr-qc/0008066
# App. B, and K1 from the secondary compilation LIGO-T970130-v4 App. D. The
# K1 primary source JGW-G1503824 (KAGRA DocDB 3824) remains access-restricted
# and unconfirmed; do not treat the K1 parameters as primary-source verified.
# Arm lengths are nominal design metadata (4000 m for H1/L1, 3000 m for
# V1/K1) rather than the surveyed or LAL midpoint lengths used previously.
# Additional geodetic sites are transcribed from data/geometry.toml, with arm
# tilts in radians. C1 and C2 reuse the H1 and L1 site geometry and published
# arm altitudes, respectively, with 40 km nominal arms.
"""
    detectors

Named tuple of predefined `Detector` instances: `H1`, `L1`, `V1`, `K1`,
`E1`–`E3`, `S1`, `S2`, `R1`, `R2`, `C1`, and `C2`.
Access a detector with `detectors.H1` or `detectors[:H1]`. H1/L1/V1/K1 use
the documented WGS-84 geodetic parameters and nominal design arm lengths;
additional sites use the bundled geodetic catalog and nominal design arm
lengths.
"""
const detectors = (
    H1 = Detector(;
        latitude = 0.8107952638302022,
        longitude = -2.084056769166123,
        elevation = 142.554,
        xarm_azimuth = 5.65487724843714,
        yarm_azimuth = 4.084080921642243,
        xarm_tilt = -6.195e-4,
        yarm_tilt = 1.25e-5,
        arm_lengths = (4000.0, 4000.0),
    ),
    L1 = Detector(;
        latitude = 0.533423135055784,
        longitude = -1.584309370782929,
        elevation = -6.574,
        xarm_azimuth = 4.403177723455114,
        yarm_azimuth = 2.8323813966602174,
        xarm_tilt = -3.121e-4,
        yarm_tilt = -6.107e-4,
        arm_lengths = (4000.0, 4000.0),
    ),
    V1 = Detector(;
        latitude = 0.7615118398425819,
        longitude = 0.18333805212847526,
        elevation = 51.884,
        xarm_azimuth = 0.33916285222304987,
        yarm_azimuth = 5.05155183260774,
        arm_lengths = (3000.0, 3000.0),
    ),
    K1 = Detector(;
        latitude = 0.6355068496899493,
        longitude = 2.3964410153317584,
        elevation = 414.181,
        xarm_azimuth = 1.0541131546659037,
        yarm_azimuth = 5.766505430436702,
        xarm_tilt = 0.0031414,
        yarm_tilt = -0.003627,
        arm_lengths = (3000.0, 3000.0),
    ),
    E1 = Detector(;
        latitude = 0.761487152645126,
        longitude = 0.1832595714594046,
        elevation = 52,
        xarm_azimuth = 0.3391174736624982,
        yarm_azimuth = 5.575105229645487,
        arm_lengths = (10000.0, 10000.0),
    ),
    E2 = Detector(;
        latitude = 0.7630579489719208,
        longitude = 0.18413223608540177,
        elevation = 60,
        xarm_azimuth = 4.527907678448889,
        yarm_azimuth = 3.4807101272522916,
        arm_lengths = (10000.0, 10000.0),
    ),
    E3 = Detector(;
        latitude = 0.7627088831215221,
        longitude = 0.18186330805780915,
        elevation = 60,
        xarm_azimuth = 2.4335125760556933,
        yarm_azimuth = 1.3863150248590959,
        arm_lengths = (10000.0, 10000.0),
    ),
    S1 = Detector(;
        latitude = 0.7071492352663692,
        longitude = 0.1643518378961327,
        elevation = 300,
        xarm_azimuth = 1.5707963267948966,
        yarm_azimuth = 0.0,
        arm_lengths = (15000.0, 15000.0),
    ),
    S2 = Detector(;
        latitude = 0.7071492352663692,
        longitude = 0.1643518378961327,
        elevation = 300,
        xarm_azimuth = 1.5707963267948966,
        yarm_azimuth = 0.0,
        arm_lengths = (15000.0, 15000.0),
    ),
    R1 = Detector(;
        latitude = 0.8852843261164459,
        longitude = 0.1033331879916865,
        elevation = 300,
        xarm_azimuth = 1.5707963267948966,
        yarm_azimuth = 0.0,
        arm_lengths = (15000.0, 15000.0),
    ),
    R2 = Detector(;
        latitude = 0.8852843261164459,
        longitude = 0.1033331879916865,
        elevation = 0,
        xarm_azimuth = 0.7853981633974483,
        yarm_azimuth = 5.497787143782138,
        arm_lengths = (15000.0, 15000.0),
    ),
    # C1/C2 reuse the H1/L1 site coordinates, azimuths and arm altitudes from
    # LIGO-T980044-10 with Cosmic Explorer's 40 km nominal arms.
    C1 = Detector(;
        latitude = 0.8107952638302022,
        longitude = -2.084056769166123,
        elevation = 142.554,
        xarm_azimuth = 5.65487724843714,
        yarm_azimuth = 4.084080921642243,
        xarm_tilt = -6.195e-4,
        yarm_tilt = 1.25e-5,
        arm_lengths = (40000.0, 40000.0),
    ),
    C2 = Detector(;
        latitude = 0.533423135055784,
        longitude = -1.584309370782929,
        elevation = -6.574,
        xarm_azimuth = 4.403177723455114,
        yarm_azimuth = 2.8323813966602174,
        xarm_tilt = -3.121e-4,
        yarm_tilt = -6.107e-4,
        arm_lengths = (40000.0, 40000.0),
    ),
)
