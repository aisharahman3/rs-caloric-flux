// caloric-flux — steady-state heat transfer, three modes plus resistance networks.
//
// Sign convention: heat flows from hot to cold, and all the flux functions
// return a positive number when the first ("hot") temperature is the larger.
// Temperatures are absolute (kelvin) for radiation; for conduction and
// convection only differences matter, so either scale works there.

/// Stefan-Boltzmann constant, W/(m²·K⁴).
pub const SIGMA: f64 = 5.670374419e-8;

pub mod conduction {
    //! Fourier's law for a plane wall.

    /// Heat rate through a flat slab of area `a`, thickness `l`, conductivity `k`.
    ///
    /// Q = k A (T_hot − T_cold) / L   [watts]
    pub fn slab(k: f64, a: f64, l: f64, t_hot: f64, t_cold: f64) -> f64 {
        k * a * (t_hot - t_cold) / l
    }

    /// Thermal resistance of a slab, K/W. R = L / (k A).
    pub fn resistance(k: f64, a: f64, l: f64) -> f64 {
        l / (k * a)
    }
}

pub mod convection {
    //! Newton's law of cooling.

    /// Convective heat rate: Q = h A (T_surface − T_fluid).
    pub fn newton(h: f64, a: f64, t_surface: f64, t_fluid: f64) -> f64 {
        h * a * (t_surface - t_fluid)
    }

    /// Convective film resistance, K/W. R = 1 / (h A).
    pub fn resistance(h: f64, a: f64) -> f64 {
        1.0 / (h * a)
    }
}

pub mod radiation {
    //! Gray-body radiation exchange with the surroundings.
    use super::SIGMA;

    /// Net radiant heat rate from a surface of emissivity `eps`, area `a`,
    /// at absolute temperature `t_surf`, to surroundings at `t_surr`.
    ///
    /// Q = ε σ A (T_surf⁴ − T_surr⁴). Both temperatures MUST be in kelvin.
    pub fn net(eps: f64, a: f64, t_surf: f64, t_surr: f64) -> f64 {
        eps * SIGMA * a * (t_surf.powi(4) - t_surr.powi(4))
    }

    /// The equivalent linearised radiation coefficient h_r such that
    /// Q = h_r A (T_surf − T_surr). Handy for lumping radiation into an
    /// overall convection-plus-radiation coefficient.
    pub fn linearized_coeff(eps: f64, t_surf: f64, t_surr: f64) -> f64 {
        eps * SIGMA * (t_surf + t_surr) * (t_surf * t_surf + t_surr * t_surr)
    }
}

/// A one-dimensional thermal-resistance network in series (a composite wall,
/// say plaster + brick + insulation). Add resistances in order; the driving
/// temperature difference divides across them like voltage across resistors.
#[derive(Debug, Default, Clone)]
pub struct SeriesWall {
    resistances: Vec<f64>,
}

impl SeriesWall {
    pub fn new() -> Self {
        SeriesWall {
            resistances: Vec::new(),
        }
    }

    /// Append a conductive layer (thickness `l`, conductivity `k`, area `a`).
    pub fn with_layer(mut self, k: f64, a: f64, l: f64) -> Self {
        self.resistances.push(conduction::resistance(k, a, l));
        self
    }

    /// Append a convective boundary film with coefficient `h` over area `a`.
    pub fn with_film(mut self, h: f64, a: f64) -> Self {
        self.resistances.push(convection::resistance(h, a));
        self
    }

    /// Total series resistance, K/W.
    pub fn total_resistance(&self) -> f64 {
        self.resistances.iter().sum()
    }

    /// Steady heat rate for an overall temperature drop `delta_t`.
    pub fn heat_rate(&self, delta_t: f64) -> f64 {
        delta_t / self.total_resistance()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conduction_through_a_window() {
        // 1 m² pane of glass, 4 mm thick, k = 1.4 W/m·K, 20 K across it.
        let q = conduction::slab(1.4, 1.0, 0.004, 293.0, 273.0);
        assert!((q - 7000.0).abs() < 1e-6);
    }

    #[test]
    fn radiation_black_body_reference() {
        // A 1 m² black surface (ε=1) at 1000 K into 0 K surroundings radiates
        // σ·T⁴ = 5.670374419e-8 · 1e12 ≈ 56703.7 W.
        let q = radiation::net(1.0, 1.0, 1000.0, 0.0);
        assert!((q - 56703.74419).abs() < 1e-2);
    }

    #[test]
    fn linearized_radiation_matches_exact_at_a_point() {
        // h_r·(Ts−Tsurr) must reproduce the exact net flux per unit area.
        let (eps, ts, tsurr) = (0.85, 400.0, 300.0);
        let exact = radiation::net(eps, 1.0, ts, tsurr);
        let approx = radiation::linearized_coeff(eps, ts, tsurr) * (ts - tsurr);
        assert!((exact - approx).abs() < 1e-6);
    }

    #[test]
    fn newton_cooling_sign() {
        // Hot plate loses heat; cold plate gains (negative).
        assert!(convection::newton(25.0, 2.0, 350.0, 300.0) > 0.0);
        assert!(convection::newton(25.0, 2.0, 280.0, 300.0) < 0.0);
    }

    #[test]
    fn composite_wall_series() {
        // Two identical 1 K/W layers in series → 2 K/W total, half the flux.
        let wall = SeriesWall::new()
            .with_layer(0.5, 2.0, 1.0) // R = 1/(0.5*2)*1 = 1.0
            .with_layer(0.5, 2.0, 1.0);
        assert!((wall.total_resistance() - 2.0).abs() < 1e-12);
        assert!((wall.heat_rate(10.0) - 5.0).abs() < 1e-12);
    }

    #[test]
    fn wall_plus_films_reduces_flux() {
        let bare = SeriesWall::new().with_layer(1.0, 1.0, 0.1);
        let filmed = SeriesWall::new()
            .with_film(10.0, 1.0)
            .with_layer(1.0, 1.0, 0.1)
            .with_film(10.0, 1.0);
        // Adding boundary films can only add resistance → lower heat rate.
        assert!(filmed.heat_rate(50.0) < bare.heat_rate(50.0));
    }
}
