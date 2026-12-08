#[cfg(feature = "scalar_field")]
pub mod fr;
#[cfg(feature = "scalar_field")]
pub use self::fr::*;

#[cfg(feature = "curve")]
pub mod fq;
#[cfg(feature = "curve")]
pub use self::fq::*;

#[cfg(feature = "curve")]
pub mod fq2;
#[cfg(feature = "curve")]
pub use self::fq2::*;

#[cfg(feature = "curve")]
pub mod fq4;
#[cfg(feature = "curve")]
pub use self::fq4::*;

#[cfg(feature = "curve")]
pub mod fq8;
#[cfg(feature = "curve")]
pub use self::fq8::*;

#[cfg(feature = "curve")]
pub mod fq24;
#[cfg(feature = "curve")]
pub use self::fq24::*;

#[cfg(feature = "curve")]
pub mod fq48;
#[cfg(feature = "curve")]
pub use self::fq48::*;

#[cfg(all(feature = "curve", test))]
mod tests;
