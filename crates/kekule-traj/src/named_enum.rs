//! The `named_enum!` macro, which gives a data-less public enum its stable
//! text names, as `kekule` names its own.

/// Defines, for an enum of the calling module, `ALL`, `name`, and the
/// `Display` and `FromStr` that write and read the name, from one list of
/// variants in declaration order. The compiler checks that the list is
/// complete. The second argument is the noun of the error message.
macro_rules! named_enum {
    (
        $(#[$meta:meta])*
        $enum:ident, $what:literal, {
            $($variant:ident => $name:literal,)+
        }
    ) => {
        impl $enum {
            /// Every value, in declaration order.
            pub const ALL: [Self; [$($name),+].len()] = [$(Self::$variant),+];

            $(#[$meta])*
            ///
            /// The name is stable, `Display` writes it, and `FromStr` reads
            /// exactly it.
            pub const fn name(self) -> &'static str {
                match self {
                    $(Self::$variant => $name,)+
                }
            }
        }

        /// Writes [`Self::name`].
        impl std::fmt::Display for $enum {
            fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                formatter.write_str(self.name())
            }
        }

        /// Reads a [`Self::name`], in its exact spelling.
        impl std::str::FromStr for $enum {
            type Err = kekule_core::diagnostics::UnknownName;

            fn from_str(name: &str) -> Result<Self, Self::Err> {
                Self::ALL
                    .into_iter()
                    .find(|value| value.name() == name)
                    .ok_or_else(|| kekule_core::diagnostics::UnknownName::new($what, name))
            }
        }
    };
}
