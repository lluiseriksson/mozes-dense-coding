import Lake
open Lake DSL

package «MozesDenseCoding» where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib «MozesDenseCoding» where
  roots := #[`MozesDenseCoding]
