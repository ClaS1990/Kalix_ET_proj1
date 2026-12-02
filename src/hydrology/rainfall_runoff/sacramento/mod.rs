use libm::ceil;
use crate::hydrology::routing::unit_hydrograph::uh_prealloc_32::UHPrealloc32;

const PDN20: f64 = 5.08;
const PDNOR: f64 = 25.4;

/// The equation that converts evaporative demand into evaporation from the
/// two tension water stores: E1 from the upper zone and E3 from the lower.
/// `Sacramento` is the model's own form: E1 = PET * UZTWC / UZTWM and
/// E3 = residual * LZTWC / (UZTWM + LZTWM), where the residual is the PET
/// that E1 and E2 leave. The others are MARRMoT flux functions (Knoben et
/// al., 2019), the five ranked highest by Burns et al. (2026, HESS 30,
/// 4509-4528, Table 3), with the same p1, p2 for both stores:
/// - E1 takes S = UZTWC, Smax = UZTWM, Ep = PET;
/// - E3 takes S = LZTWC, Smax = UZTWM + LZTWM, Ep = the residual, as the
///   native form does, so only the scaling changes.
///
/// MARRMoT's `S/dt` cap is not applied inside the equation. For E1 the
/// model's own exhaustion logic caps it at UZTWC and passes the unmet PET to
/// the upper zone free water (E2), as for the native equation; E3 is capped
/// at LZTWC. The other terms (E2, E5 and riparian) keep their native formulas.
#[derive(Default, Clone, Copy, Debug, PartialEq, Eq)]
pub enum EtEquation {
    /// Native Sacramento: Ep * S / Smax.
    #[default]
    Sacramento,
    /// evap_3: min(Ep * S / (p1 * Smax), Ep). p1 is the wilting point as a
    /// fraction of Smax. p2 is not used.
    Evap3,
    /// evap_4: Ep * max(0, p1 * (S - p2*Smax) / (Smax - p2*Smax)). p1 is a
    /// scaling factor, p2 the wilting point as a fraction of Smax.
    Evap4,
    /// evap_8, single store (S1/(S1+S2) = 1): min(p1 * Ep, p1 * Ep * S / p2).
    /// p1 is the vegetated fraction, p2 the wilting point [mm].
    Evap8,
    /// evap_19: min(Ep, p1 * Ep * (S / Smax)^p2). p1 is a linear scaling
    /// factor, p2 an exponent.
    Evap19,
    /// evap_21: Ep * max(p2, min(S / p1, 1)). p1 is the wilting point [mm],
    /// p2 the minimum rate as a fraction of Ep.
    Evap21,
}

impl EtEquation {
    /// Parses a model-file name; `None` for anything unrecognised. Accepts
    /// the MARRMoT names (`evap_19`) and the bare equation numbers (`19`).
    pub fn from_name(name: &str) -> Option<Self> {
        match name.trim().to_lowercase().as_str() {
            "sacramento" | "default" => Some(EtEquation::Sacramento),
            "evap_3" | "3" => Some(EtEquation::Evap3),
            "evap_4" | "4" => Some(EtEquation::Evap4),
            "evap_8" | "8" => Some(EtEquation::Evap8),
            "evap_19" | "19" => Some(EtEquation::Evap19),
            "evap_21" | "21" => Some(EtEquation::Evap21),
            _ => None,
        }
    }

    /// The model-file name, the inverse of `from_name`.
    pub fn as_name(self) -> &'static str {
        match self {
            EtEquation::Sacramento => "sacramento",
            EtEquation::Evap3 => "evap_3",
            EtEquation::Evap4 => "evap_4",
            EtEquation::Evap8 => "evap_8",
            EtEquation::Evap19 => "evap_19",
            EtEquation::Evap21 => "evap_21",
        }
    }

    /// The optimisable parameter names the equation uses.
    pub fn parameter_names(self) -> &'static [&'static str] {
        match self {
            EtEquation::Sacramento => &[],
            EtEquation::Evap3 => &["et_p1"],
            _ => &["et_p1", "et_p2"],
        }
    }
}

#[derive(Default)]
#[derive(Clone)]
pub struct Sacramento {
    // Sacramento model parameters
    #[allow(dead_code)]
    name: String,

    // Variable stuff
    runoff: f64,
    rainfall: f64,      // Rainfall [mm]
    pet: f64,           // Evap [mm]
    baseflow: f64,      // Baseflow
    quickflow: f64,     // Quickflow

    // Unit hydrograph
    unit_hydrograph: UHPrealloc32,
    laguh: f64,         // Optional parametrisation of a unit hydrograph's lag (use set_laguh() to modify)

    // Parameters (public for optimisation)
    pub adimp: f64,
    pub lzfpm: f64,
    pub lzfsm: f64,
    pub lzpk: f64,
    pub lzsk: f64,
    pub lztwm: f64,
    pub pctim: f64,
    pub pfree: f64,
    pub rexp: f64,
    pub rserv: f64,
    pub sarva: f64,
    pub side: f64,
    pub ssout: f64,
    pub uzfwm: f64,
    pub uzk: f64,
    pub uztwm: f64,
    pub zperc: f64,

    // Evapotranspiration equation for E1 and its parameters (see EtEquation)
    pub et_equation: EtEquation,
    pub et_p1: f64,
    pub et_p2: f64,

    // Flow components (public)
    pub roimp: f64,
    pub flobf: f64,
    pub floin: f64,
    pub flosf: f64,

    // Evapotranspiration components (public), each a depth [mm] over the whole
    // catchment, so they sum to the total: aet = et_uztw + et_uzfw + et_lztw
    // + et_adimp + et_riparian.
    pub et_uztw: f64,       // E1, from upper zone tension water, scaled by the pervious fraction
    pub et_uzfw: f64,       // E2, from upper zone free water, scaled by the pervious fraction
    pub et_lztw: f64,       // E3, from lower zone tension water, scaled by the pervious fraction
    pub et_adimp: f64,      // E5, from the ADIMP store, scaled by ADIMP
    pub et_riparian: f64,   // E4, from channel flow, limited to PET * SARVA
    pub aet: f64,           // Total actual evapotranspiration

    // TODO: which of these can be moved into the functions?
    // Other internal vars
    adimc: f64,
    alzfpc: f64,
    alzfpm: f64,
    alzfsc: f64,
    alzfsm: f64,
    channelflow: f64,
    evapuzfw: f64,
    flwbf: f64,
    flwsf: f64,
    lzfpc: f64,
    lzfsc: f64,
    lztwc: f64,
    pbase: f64,
    perc: f64,
    uzfwc: f64,
    uztwc: f64,

    // Pre-calculated parameter-dependent constants (for performance)
    pervious_area_fraction: f64,  // = 1.0 - pctim - adimp
    side_factor: f64,              // = 1.0 / (1.0 + side)
    reserved_lower_zone: f64,      // = rserv * (lzfpm + lzfsm)
}

impl Sacramento {

    pub fn new() -> Self {
        // Create a struct with preliminary values
        let mut ans = Self {
            ..Default::default()
        };
        ans.set_params_default();
        ans.initialize_state_empty();
        ans
    }


    fn set_params_default(&mut self) -> &mut Self {
        self.rserv = 0.3;
        self.set_params(
            0.01, 40.0, 23.0, 0.009,
            0.043, 130.0, 0.01, 0.063,
            1.0, 0.01, 0.0, 0.0, 40.0,
            0.245, 50.0, 40.0, 0.1)
    }


    pub fn set_params(&mut self,
                  adimp: f64, lzfpm: f64, lzfsm: f64, lzpk: f64,
                  lzsk: f64, lztwm: f64, pctim: f64, pfree: f64,
                  rexp: f64, sarva: f64, side: f64, ssout: f64,
                  uzfwm: f64, uzk: f64, uztwm: f64, zperc: f64,
                  laguh: f64) -> &mut Self {
        self.adimp = adimp;
        self.lzfpm = lzfpm;
        self.lzfsm = lzfsm;
        self.lzpk = lzpk;
        self.lzsk = lzsk;
        self.lztwm = lztwm;
        self.pctim = pctim;
        self.pfree = pfree;
        self.rserv = 0.3;
        self.rexp = rexp;
        self.sarva = sarva;
        self.side = side;
        self.ssout = ssout;
        self.uzfwm = uzfwm;
        self.uzk = uzk;
        self.uztwm = uztwm;
        self.zperc = zperc;
        self.laguh = laguh;
        self.set_uh_ordinates_using_laguh()
    }

    pub fn set_params_by_vec(&mut self, vec_params: Vec<f64>) {
        self.rserv = 0.3;
        self.adimp = vec_params[0];
        self.lzfpm = vec_params[1];
        self.lzfsm = vec_params[2];
        self.lzpk = vec_params[3];
        self.lzsk = vec_params[4];
        self.lztwm = vec_params[5];
        self.pctim = vec_params[6];
        self.pfree = vec_params[7];
        self.rexp = vec_params[8];
        self.sarva = vec_params[9];
        self.side = vec_params[10];
        self.ssout = vec_params[11];
        self.uzfwm = vec_params[12];
        self.uzk = vec_params[13];
        self.uztwm = vec_params[14];
        self.zperc = vec_params[15];
        self.set_laguh(vec_params[16]);
    }

    //
    pub fn get_params_as_vec(&self) -> Vec<f64> {
        vec![
            self.adimp,
            self.lzfpm,
            self.lzfsm,
            self.lzpk,
            self.lzsk,
            self.lztwm,
            self.pctim,
            self.pfree,
            self.rexp,
            self.sarva,
            self.side,
            self.ssout,
            self.uzfwm,
            self.uzk,
            self.uztwm,
            self.zperc,
            self.laguh,
        ]
    }

    pub fn set_uh_ordinates_using_laguh(&mut self) -> &mut Self {
        // How big does the kernel need to be?
        let high_ordinate_position = ceil(self.laguh) as usize;
        let kernel_len = high_ordinate_position + 1;

        // Create the unit hydrograph
        self.unit_hydrograph = UHPrealloc32::new(kernel_len);

        // Set the kernel ordinates
        let low_ordinate_value = ceil(self.laguh) - self.laguh;
        let high_ordinate_value = 1f64 - low_ordinate_value;
        for i in 0..kernel_len {
            if i == high_ordinate_position {
                self.unit_hydrograph.set_kernel(i, high_ordinate_value);
            } else if i == (high_ordinate_position - 1) {
                self.unit_hydrograph.set_kernel(i, low_ordinate_value);
            } else {
                self.unit_hydrograph.set_kernel(i, 0f64);
            }
        }
        self
    }


    /// Public setter for laguh parameter
    ///
    /// This method sets the laguh value and updates the unit hydrograph ordinates.
    /// Use this instead of directly setting laguh to ensure the unit hydrograph stays synchronized.
    pub fn set_laguh(&mut self, value: f64) -> &mut Self {
        self.laguh = value;
        self.set_uh_ordinates_using_laguh()
    }


    /// Public getter for laguh parameter
    pub fn get_laguh(&self) -> f64 {
        self.laguh
    }


    /// Evaporation demand from a tension water store under `et_equation`,
    /// before it is limited by the water the store holds: `ep` is the
    /// demand offered to the store, `s` its content and `smax` its capacity
    /// (> 0). Not called for the native equation, whose E1 and E3 forms
    /// differ and are written out where they are used.
    #[inline]
    fn et_equation_demand(&self, ep: f64, s: f64, smax: f64) -> f64 {
        let p1 = self.et_p1;
        let p2 = self.et_p2;
        let ratio = s / smax;
        match self.et_equation {
            EtEquation::Sacramento => ep * ratio,
            EtEquation::Evap3 => {
                // A wilting point of 0 makes the store always unstressed
                if p1 > 0.0 { ep * (ratio / p1).min(1.0) } else { ep }
            }
            EtEquation::Evap4 => {
                // A wilting point at or above capacity leaves no stress range
                if p2 < 1.0 { ep * (p1 * (ratio - p2) / (1.0 - p2)).max(0.0) } else { 0.0 }
            }
            EtEquation::Evap8 => {
                let stress = if p2 > 0.0 { (s / p2).min(1.0) } else { 1.0 };
                (p1 * ep * stress).max(0.0)
            }
            EtEquation::Evap19 => ep.min(p1 * ratio.max(0.0).powf(p2) * ep),
            EtEquation::Evap21 => {
                let stress = if p1 > 0.0 { (s / p1).min(1.0) } else { 1.0 };
                ep * p2.max(stress)
            }
        }
    }


    /// Test-only access to internal upper-zone state, letting tests drive the
    /// evaporation branches directly without contriving a spin-up sequence.
    /// Resets `adimc` to its starting condition (adimc = uztwc + lztwc), as
    /// `initialize_state_empty` does.
    #[cfg(test)]
    pub(crate) fn set_uz_state_for_test(&mut self, uztwc: f64, uzfwc: f64, evapuzfw: f64) {
        self.uztwc = uztwc;
        self.uzfwc = uzfwc;
        self.evapuzfw = evapuzfw;
        self.adimc = self.uztwc + self.lztwc;
    }

    /// Test-only access to the lower zone tension water, as
    /// `set_uz_state_for_test` gives to the upper zone. Resets `adimc` the same way.
    #[cfg(test)]
    pub(crate) fn set_lztw_for_test(&mut self, lztwc: f64) {
        self.lztwc = lztwc;
        self.adimc = self.uztwc + self.lztwc;
    }

    /// Test-only counterpart of `set_uz_state_for_test`: (uztwc, uzfwc, evapuzfw).
    #[cfg(test)]
    pub(crate) fn get_uz_state_for_test(&self) -> (f64, f64, f64) {
        (self.uztwc, self.uzfwc, self.evapuzfw)
    }

    /*
    Reset the model to empty, and update other internal states accordingly.
    This is the only function you need to call if you want to reset the model.
     */
    pub fn initialize_state_empty(&mut self) -> &mut Self {

        // Set all the stores empty
        self.rainfall = 0f64;
        self.pet = 0f64;
        self.uzfwc = 0f64;
        self.uztwc = 0f64;
        self.lzfpc = 0f64;
        self.lzfsc = 0f64;
        self.lztwc = 0f64;
        self.roimp = 0f64;
        self.flobf = 0f64;
        self.flosf = 0f64;
        self.floin = 0f64;
        self.flwbf = 0f64;
        self.flwsf = 0f64;
        self.evapuzfw = 0f64;
        self.et_uztw = 0f64;
        self.et_uzfw = 0f64;
        self.et_lztw = 0f64;
        self.et_adimp = 0f64;
        self.et_riparian = 0f64;
        self.aet = 0f64;

        // Set the UH empty
        self.unit_hydrograph.reset_state_to_empty();

        // Update the other state variables that depend on the storages
        self.alzfsm = self.lzfsm * (1f64 + self.side);
        self.alzfpm = self.lzfpm * (1f64 + self.side);
        self.alzfsc = self.lzfsc * (1f64 + self.side);
        self.alzfpc = self.lzfpc * (1f64 + self.side);
        self.pbase = self.alzfsm * self.lzsk + self.alzfpm * self.lzpk;
        self.adimc = self.uztwc + self.lztwc;

        // Pre-calculate parameter-dependent constants for performance
        self.pervious_area_fraction = 1.0 - self.pctim - self.adimp;
        self.side_factor = 1.0 / (1.0 + self.side);
        self.reserved_lower_zone = self.rserv * (self.lzfpm + self.lzfsm);

        // Return self
        self
    }


    /**
     *
     */
    pub fn run_step(&mut self, pliq: f64, evapt: f64) -> f64 {

        // Rainfall and evap
        self.rainfall = pliq;
        self.pet = evapt;

        // Evaporation from upper zone tension water
        let mut evapuztw = 0f64;
        if self.uztwm > 0f64 {
            evapuztw = if self.et_equation == EtEquation::Sacramento {
                evapt * self.uztwc / self.uztwm
            } else {
                self.et_equation_demand(evapt, self.uztwc, self.uztwm)
            };
        }

        // Evaporation from upper zone free water: free water supplies whatever
        // evaporative demand is left after tension water has contributed
        // (E2 = min(UZFWC, demand - E1), matching Fors Sacramento.cs).
        if self.uztwc < evapuztw {
            evapuztw = self.uztwc;
            self.uztwc = 0f64;
            self.evapuzfw = (evapt - evapuztw).min(self.uzfwc);
            self.uzfwc -= self.evapuzfw;
        } else {
            self.uztwc -= evapuztw;
            self.evapuzfw = 0f64;
        }

        // If upper zone free water ratio exceeds the upper tension zone ratio,
        // transfer free water into tension water to make the ratios equal
        let mut ratiouztw = 1f64;
        if self.uztwm > 0f64 {
            ratiouztw = self.uztwc / self.uztwm;
        }
        let mut ratiouzfw = 1f64;
        if self.uzfwm > 0f64 {
            ratiouzfw = self.uzfwc / self.uzfwm;
        }
        if ratiouzfw > ratiouztw {
            ratiouztw = (self.uztwc + self.uzfwc) / (self.uztwm + self.uzfwm);
            self.uztwc = self.uztwm * ratiouztw;
            self.uzfwc = self.uzfwm * ratiouztw;
        }

        // Evaporation from adimp and lower zone tension water
        let mut e3 = 0f64;
        let mut e5 = 0f64;
        if self.uztwm + self.lztwm > 0f64 {
            if self.et_equation == EtEquation::Sacramento {
                e3 = self.lztwc.min((evapt - evapuztw - self.evapuzfw) *
                    self.lztwc / (self.uztwm + self.lztwm));
            } else {
                // The equation replaces the native linear scaling only: the
                // same relative storage, LZTWC / (UZTWM + LZTWM), and the same
                // demand, the PET that E1 and E2 leave
                let residual = (evapt - evapuztw - self.evapuzfw).max(0f64);
                e3 = self.lztwc.min(self.et_equation_demand(residual, self.lztwc, self.uztwm + self.lztwm));
            }
            e5 = self.adimc.min(evapuztw + ((evapt - evapuztw - self.evapuzfw) *
                (self.adimc - evapuztw - self.uztwc) / (self.uztwm + self.lztwm)));
        }

        // Transpiration from lower zone tension water
        self.lztwc -= e3;

        // Adjust impervious area store
        self.adimc -= e5;
        self.evapuzfw = self.evapuzfw * self.pervious_area_fraction;

        // Evapotranspiration components as depths over the whole catchment
        self.et_uztw = evapuztw * self.pervious_area_fraction;
        self.et_uzfw = self.evapuzfw;
        self.et_lztw = e3 * self.pervious_area_fraction;
        self.et_adimp = e5 * self.adimp;

        // Resupply lower zone tension with water from the lower zone free, if more water is available there.
        let mut ratiolztw = 1f64;
        if self.lztwm > 0f64 {
            ratiolztw = self.lztwc / self.lztwm;
        }

        let mut ratiolzfw = 1f64;
        if (self.alzfpm + self.alzfsm - self.reserved_lower_zone + self.lztwm) > 0f64 {
            ratiolzfw = (self.alzfpc + self.alzfsc - self.reserved_lower_zone + self.lztwc) /
                (self.alzfpm + self.alzfsm - self.reserved_lower_zone + self.lztwm);
        }

        if ratiolztw < ratiolzfw {
            let transferred = (ratiolzfw - ratiolztw) * self.lztwm;
            self.lztwc += transferred;
            self.alzfsc -= transferred;
            if self.alzfsc < 0f64 {
                self.alzfpc += self.alzfsc;
                self.alzfsc = 0f64;
            }
        }

        // Runoff from the impervious or water covered area
        //let mut roimp = pliq * self.pctim;
        self.roimp = pliq * self.pctim;

        // Reduce the rain by the amount of upper zone tension water deficiency
        let mut pav = pliq + self.uztwc - self.uztwm;
        if pav < 0f64 {
            // Fill the upper zone tension water as much as rain permits
            self.adimc += pliq;
            self.uztwc += pliq;
            pav = 0f64;
        } else {
            self.adimc += self.uztwm - self.uztwc;
            self.uztwc = self.uztwm;
        }

        let mut adj = 1f64;
        let mut itime= 1usize;
        if pav <= PDN20 {
            itime = 2;
        } else {
            if pav < PDNOR {
                adj = 0.5 * (pav / PDNOR).sqrt();
            } else {
                adj = 1f64 - 0.5 * PDNOR / pav;
            }
        }

        // We reset these reporting vars to zero so they can be calculated in the below loop.
        self.flobf = 0f64;
        self.flosf = 0f64;
        self.floin = 0f64;

        let hpl = self.alzfpm / (self.alzfpm + self.alzfsm);
        for _ in itime..=2 {
            let ninc = 1 + ((self.uzfwc * adj + pav ) * 0.2).floor() as usize;
            let mut dinc = 1f64 / (ninc as f64);
            let pinc = pav * dinc;
            dinc = dinc * adj;

            let duz:f64;
            let dlzp:f64;
            let dlzs:f64;
            if (ninc == 1) && (adj >= 1f64) {
                duz = self.uzk;
                dlzp = self.lzpk;
                dlzs = self.lzsk;
            } else {
                if self.uzk < 1f64 {
                    duz = 1f64 - (1f64 - self.uzk).powf(dinc);
                } else {
                    duz = 1f64;
                }
                if self.lzpk < 1f64 {
                    dlzp = 1f64 - (1f64 - self.lzpk).powf(dinc);
                } else {
                    dlzp = 1f64;
                }
                if self.lzsk < 1f64 {
                    dlzs = 1f64 - (1f64 - self.lzsk).powf(dinc);
                } else {
                    dlzs = 1f64;
                }
            }

            // Drainage and percolation
            for _ in 1..=ninc {
                let ratio = (self.adimc - self.uztwc) / self.lztwm;
                let mut addro = pinc * ratio * ratio;

                // Baseflow from the lower zone primary
                if self.alzfpc > 0f64 {
                    let bf = self.alzfpc * dlzp;
                    self.alzfpc -= bf;
                    self.flobf += bf;
                } else {
                    self.alzfpc = 0f64;
                }

                // Baseflow from the lower zone supplemental
                if self.alzfsc > 0f64 {
                    let bf = self.alzfsc * dlzs;
                    self.alzfsc -= bf;
                    self.flobf += bf;
                } else {
                    self.alzfsc = 0f64;
                }

                // Adjust the upper zone for percolation and interflow
                if self.uzfwc > 0f64 {
                    // Determine percolation from the upper zone free water
                    // limited to available water and lower zone airspace
                    let mut lzair = self.lztwm - self.lztwc + self.alzfsm - self.alzfsc + self.alzfpm - self.alzfpc;
                    if lzair > 0f64 {
                        self.perc = (self.pbase * dinc * self.uzfwc) / self.uzfwm;
                        self.perc = self.uzfwc.min(self.perc * (1f64 + (self.zperc *
                            (1f64 - (self.alzfpc + self.alzfsc + self.lztwc)
                                / (self.alzfpm + self.alzfsm + self.lztwm)).powf(self.rexp))));
                        self.perc = self.perc.min(lzair);
                        self.uzfwc -= self.perc;
                    } else {
                        self.perc = 0f64;
                    }

                    // Compute the interflow
                    let transferred = duz * self.uzfwc;
                    self.floin += transferred;
                    self.uzfwc -= transferred;

                    // Distribute water to lower zone tension and free water stores
                    let mut perctw = (self.perc * (1f64 - self.pfree)).min(self.lztwm - self.lztwc);
                    let mut percfw = self.perc - perctw;

                    // Shift any excess lower zone free water percolation to the lower zone tension water store
                    lzair = self.alzfsm - self.alzfsc + self.alzfpm - self.alzfpc;
                    if percfw > lzair {
                        perctw = perctw + percfw - lzair;
                        percfw = lzair;
                    }
                    self.lztwc += perctw;

                    // Distribute water between LZ free water supplemental and primary
                    if percfw > 0f64 {
                        let ratlp = 1f64 - self.alzfpc / self.alzfpm;
                        let ratls = 1f64 - self.alzfsc / self.alzfsm;
                        let mut percs = (self.alzfsm - self.alzfsc).min(percfw * (1f64 - hpl * (2.0 * ratlp) / (ratlp + ratls)));
                        self.alzfsc += percs;

                        // Spill from supplemental to primary
                        if self.alzfsc > self.alzfsm {
                            percs += self.alzfsm - self.alzfsc;
                            self.alzfsc = self.alzfsm;
                        }
                        self.alzfpc += percfw - percs;

                        // Spill from primary to supplemental
                        if self.alzfpc > self.alzfpm {
                            self.alzfsc += self.alzfpc - self.alzfpm;
                            self.alzfpc = self.alzfpm;
                        }
                    }
                }

                // Fill upper zone free water with tension water spill
                if pinc > 0f64 {
                    pav = pinc;
                    if pav - self.uzfwm + self.uzfwc <= 0f64 {
                        self.uzfwc += pav;
                    } else {
                        pav += self.uzfwc - self.uzfwm;
                        self.uzfwc = self.uzfwm;
                        self.flosf += pav;
                        addro = addro + pav * (1f64 - addro / pinc);
                    }
                }
                self.adimc += pinc - addro;
                //roimp += addro * self.adimp;
                self.roimp += addro * self.adimp;
            }
            adj = 1f64 - adj;
            pav = 0f64;
        }

        // Compute the storage volumes, runoff components and evaporation
        self.flosf = self.flosf * self.pervious_area_fraction;
        self.floin = self.floin * self.pervious_area_fraction;
        self.flobf = self.flobf * self.pervious_area_fraction;

        // Take side out of the lower zone primary and supplemental stores
        self.lzfsc = self.alzfsc * self.side_factor;
        self.lzfpc = self.alzfpc * self.side_factor;

        // Adjust flow for unit hydrograph
        self.flwsf = self.unit_hydrograph.run_step(self.floin + self.flosf + self.roimp);

        // Baseflow loss
        self.flwbf = self.flobf / (1f64 + self.side);
        if self.flwbf < 0f64 {
            self.flwbf = 0f64;
        }

        // Calculate the BFI prior to losses, in order to keep this ratio in the final runoff and baseflow components.
        let mut ratio_baseflow = 0f64;
        let total_before_channel_losses = self.flwbf + self.flwsf;
        if total_before_channel_losses > 0f64 {
            ratio_baseflow = self.flwbf / total_before_channel_losses;
        }

        // Subtract losses from the total channel flow (going to the subsurface discharge)
        self.channelflow = 0f64.max(self.flwbf + self.flwsf - self.ssout);
        let evap_channel_water = self.channelflow.min(evapt * self.sarva);
        self.et_riparian = evap_channel_water;
        self.aet = self.et_uztw + self.et_uzfw + self.et_lztw + self.et_adimp + self.et_riparian;

        // Total runoff
        self.runoff = self.channelflow - evap_channel_water;

        // Components of total runoff
        self.baseflow = self.runoff * ratio_baseflow;
        self.quickflow = self.runoff - self.baseflow;

        //Return the results
        self.runoff
    }

    // Store contents, as depths [mm] over the pervious area. Getters, not public
    // fields like the flow components: the stores are state the next step reads,
    // so they must not be writable from outside the model.

    /// Returns the upper zone tension water [mm].
    #[inline]
    pub fn get_uztw(&self) -> f64 {
        self.uztwc
    }

    /// Returns the upper zone free water [mm].
    #[inline]
    pub fn get_uzfw(&self) -> f64 {
        self.uzfwc
    }

    /// Returns the lower zone tension water [mm].
    #[inline]
    pub fn get_lztw(&self) -> f64 {
        self.lztwc
    }

    /// Returns the lower zone primary free water [mm], with the side loss
    /// divided out, so it fills to `lzfpm`. Fors records the same.
    #[inline]
    pub fn get_lzfp(&self) -> f64 {
        self.lzfpc
    }

    /// Returns the lower zone supplemental free water [mm], with the side loss
    /// divided out, so it fills to `lzfsm`. Fors records the same.
    #[inline]
    pub fn get_lzfs(&self) -> f64 {
        self.lzfsc
    }
}
