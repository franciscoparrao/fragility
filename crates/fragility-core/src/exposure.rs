//! Modelo de exposición.

/// Vs30 nominal (m/s) cuando el activo no trae medición: suelo firme
/// genérico. La exposición real trae Vs30 del proxy topográfico USGS
/// (Wald & Allen 2007) vía `exposure-chile`.
pub const NOMINAL_VS30: f64 = 600.0;

/// Tipología constructiva del activo — las 6 clases del dataset de exposición
/// compartido (`~/proyectos/exposure-chile`, materialidad de paredes del
/// Censo 2024) más `Generic` (sin información: usa la fragilidad genérica).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Typology {
    /// Hormigón armado.
    Rc,
    /// Albañilería (confinada/no reforzada sin distinguir en V1).
    Masonry,
    /// Madera / tabique forrado.
    Timber,
    /// Ligera pobre (tabique sin forro).
    Light,
    /// Adobe / barro / quincha.
    Adobe,
    /// Materiales precarios.
    Precarious,
    /// Sin tipología conocida (default, compatibilidad con CSV de 3 columnas).
    #[default]
    Generic,
}

impl Typology {
    pub const ALL: [Typology; 7] = [
        Typology::Rc,
        Typology::Masonry,
        Typology::Timber,
        Typology::Light,
        Typology::Adobe,
        Typology::Precarious,
        Typology::Generic,
    ];

    /// Slug del dataset de exposición (columna `typology`).
    pub fn slug(self) -> &'static str {
        match self {
            Typology::Rc => "rc",
            Typology::Masonry => "masonry",
            Typology::Timber => "timber",
            Typology::Light => "light",
            Typology::Adobe => "adobe",
            Typology::Precarious => "precarious",
            Typology::Generic => "generic",
        }
    }

    /// Parsea el slug (insensible a mayúsculas). `None` si no es una
    /// tipología conocida.
    pub fn from_slug(s: &str) -> Option<Typology> {
        Typology::ALL.iter().copied().find(|t| t.slug().eq_ignore_ascii_case(s.trim()))
    }

    /// Índice estable para tablas por tipología ([`crate::fragility::FragilitySet`]).
    pub(crate) fn index(self) -> usize {
        Typology::ALL.iter().position(|&t| t == self).expect("toda tipología está en ALL")
    }
}

/// Activo expuesto. `value` = valor de reposición (misma unidad que la pérdida).
#[derive(Debug, Clone, Copy)]
pub struct Asset {
    pub lon: f64,
    pub lat: f64,
    pub value: f64,
    pub typology: Typology,
    /// Vs30 del sitio (m/s) — [`NOMINAL_VS30`] si no hay dato.
    pub vs30: f64,
}

impl Asset {
    /// Activo sin tipología conocida (`Generic`) ni Vs30 medido —
    /// compatibilidad con el esquema mínimo `lon,lat,value`.
    pub fn new(lon: f64, lat: f64, value: f64) -> Self {
        Self { lon, lat, value, typology: Typology::Generic, vs30: NOMINAL_VS30 }
    }

    pub fn with_typology(lon: f64, lat: f64, value: f64, typology: Typology) -> Self {
        Self { lon, lat, value, typology, vs30: NOMINAL_VS30 }
    }

    /// Activo completo: tipología + Vs30 del sitio.
    pub fn with_site(lon: f64, lat: f64, value: f64, typology: Typology, vs30: f64) -> Self {
        Self { lon, lat, value, typology, vs30 }
    }
}

/// Cartera de activos. El dataset real compartido con `firespread`/RiesgoView
/// vive en `~/proyectos/exposure-chile` (CSV `lon,lat,value_uf,typology,…`).
#[derive(Debug, Clone, Default)]
pub struct Exposure {
    pub assets: Vec<Asset>,
}

impl Exposure {
    pub fn new(assets: Vec<Asset>) -> Self {
        Self { assets }
    }
    pub fn total_value(&self) -> f64 {
        self.assets.iter().map(|a| a.value).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slug_roundtrip() {
        for t in Typology::ALL {
            assert_eq!(Typology::from_slug(t.slug()), Some(t));
        }
        assert_eq!(Typology::from_slug("RC"), Some(Typology::Rc));
        assert_eq!(Typology::from_slug(" masonry "), Some(Typology::Masonry));
        assert_eq!(Typology::from_slug("hormigon"), None);
    }

    #[test]
    fn default_is_generic() {
        assert_eq!(Asset::new(0.0, 0.0, 1.0).typology, Typology::Generic);
    }
}
