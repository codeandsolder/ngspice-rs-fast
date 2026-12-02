//! Native BSIM3 v3.0 circuit descriptions shared by independent reference
//! capture and solver comparison. No simulator implementation is used here.

const SIGNS: [i8; 2] = [1, -1];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// Circuit selectors shared by the independent oracle and solver witness.
pub struct Case {
    /// Physical channel polarity: +1 NMOS, -1 PMOS.
    pub sign: i8,
    /// Sign of the drain supply offset relative to channel polarity.
    pub orientation: i8,
    /// Drain and source sheet-resistance squares.
    pub squares: u8,
    /// Native CAPMOD selector.
    pub capmod: u8,
    /// Native NQS enable selector.
    pub nqs: u8,
    /// Circuit ambient temperature in Celsius.
    pub temperature: u8,
}

/// Enumerate all 96 circuit reference selectors in their committed order.
#[must_use = "the iterator yields the complete native BSIM3 v3.0 fixture matrix"]
pub fn cases() -> impl Iterator<Item = Case> {
    SIGNS.into_iter().flat_map(|sign| {
        SIGNS.into_iter().flat_map(move |orientation| {
            [0, 2].into_iter().flat_map(move |squares| {
                (0..=2).flat_map(move |capmod| {
                    (0..=1).flat_map(move |nqs| {
                        [0, 85].map(|temperature| Case {
                            sign,
                            orientation,
                            squares,
                            capmod,
                            nqs,
                            temperature,
                        })
                    })
                })
            })
        })
    })
}

impl Case {
    /// Parse the seven selector columns, leaving the measured values unread.
    ///
    /// # Errors
    /// Missing, malformed or unsupported selectors.
    pub fn parse(fields: &mut std::str::SplitWhitespace<'_>) -> Result<(Self, u8), String> {
        fn next<T: std::str::FromStr>(
            fields: &mut std::str::SplitWhitespace<'_>,
        ) -> Result<T, String> {
            fields
                .next()
                .ok_or("missing native BSIM3 v3.0 selector")?
                .parse()
                .map_err(|_| "invalid native BSIM3 v3.0 selector".to_owned())
        }
        let sign = next(fields)?;
        let orientation = next(fields)?;
        let squares = next(fields)?;
        let capmod = next(fields)?;
        let nqs = next(fields)?;
        let noimod = next(fields)?;
        let temperature = next(fields)?;
        let case = Self {
            sign,
            orientation,
            squares,
            capmod,
            nqs,
            temperature,
        };
        if !matches!(sign, -1 | 1)
            || !matches!(orientation, -1 | 1)
            || !matches!(squares, 0 | 2)
            || capmod > 2
            || nqs > 1
            || !matches!(temperature, 0 | 85)
            || !(1..=4).contains(&noimod)
        {
            return Err("unsupported native BSIM3 v3.0 fixture selector".to_owned());
        }
        Ok((case, noimod))
    }

    /// Build the physical circuit with no analysis or END statement.
    #[must_use = "the generated circuit is the input to the oracle or solver"]
    pub fn body(self, transient: bool, noimod: u8) -> String {
        let sign = f64::from(self.sign);
        let family = if self.sign > 0 { "nmos" } else { "pmos" };
        let common = 0.4;
        // The committed witnesses were generated with separate products and sums.
        // Preserve the exact deck-number input rather than fusing these operations.
        let drain = 1.2 * sign * f64::from(self.orientation);
        let supply = common + drain;
        let gate_delta = 1.5 * sign;
        let gate = common + gate_delta;
        let bulk_delta = 0.25 * sign;
        let bulk = common - bulk_delta;
        let (gate, tolerances) = if transient {
            (
                format!("sin({gate} {} 500meg)", 0.2 * sign),
                "reltol=1e-7 abstol=1e-14 vntol=1e-10",
            )
        } else {
            (
                format!("dc {gate} ac 1"),
                "reltol=1e-9 abstol=1e-15 vntol=1e-12",
            )
        };
        format!(
            "Native BSIM3 v3.0 reference\nvd supply 0 {supply}\nvg g 0 {gate}\nvb b 0 {bulk}\nvs s 0 {common}\nrl supply d 2k\nm1 d g s b mm l=1u w=5u m=2 ad=2p as=3p pd=7u ps=9u nrd={} nrs={}\n.model mm {family} level=8 version=3.0 capmod={} nqsmod={} noimod={noimod} vth0={} k1=.5 k2=-.02 tox=8n rsh=25 cgso=3e-10 cgdo=2e-10 cj=1m cjsw=1e-10 alpha0=0 js=0 elm=0\n.options temp={} tnom=27 {tolerances} gmin=0\n",
            self.squares,
            self.squares,
            self.capmod,
            self.nqs,
            0.6 * sign,
            self.temperature,
        )
    }

    /// The ordered integer key of a circuit or transient reference row.
    #[must_use = "the key identifies a captured numerical row"]
    pub fn key(self, noimod: u8) -> String {
        format!(
            "{} {} {} {} {} {noimod} {}",
            self.sign, self.orientation, self.squares, self.capmod, self.nqs, self.temperature
        )
    }
}
