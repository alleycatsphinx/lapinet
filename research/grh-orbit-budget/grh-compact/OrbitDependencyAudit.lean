import OrbitFinal
import OrbitCompositional
import Lean.Util.FoldConsts

/-! Check the actual proof terms, not merely their axiom lists. -/
open Lean Elab Command
set_option maxHeartbeats 20000000

private def orbitDependencyClosure (env : Environment) (root : Name) : NameSet := Id.run do
  let mut pending := #[root]
  let mut seen : NameSet := {}
  while !pending.isEmpty do
    let c := pending.back!
    pending := pending.pop
    if !seen.contains c then
      seen := seen.insert c
      if let some info := env.find? c then
        for d in info.getUsedConstantsAsSet.toArray do
          if !seen.contains d then pending := pending.push d
  return seen

run_cmd do
  let env ← getEnv
  let chain := [`New.zeta_zeros_on_line_linear, `New.grh_linear,
    `eventually_primeError_le_rpow_linear, `star_inequality_linear,
    `Data.integral_forms_long_linear, `Data.heightLe_volume_rows_linear,
    `Data.crude_rows_linear, `Data.gridPeriod_climb_linear,
    `Data.gridPeriod_climb_budget, `Data.hasBudgetRouteStep,
    `Data.descent_past_gridPathMap_budget, `Data.IsBudgetTidy.exists_square_move_budget]
  for (a,b) in chain.zip chain.tail! do
    let some info := env.find? a | throwError "Missing declaration: {a}"
    unless info.getUsedConstantsAsSet.contains b do
      throwError "Missing refined dependency: {a} -> {b}"
    logInfo m!"Verified direct dependency: {a} -> {b}"
  for root in [`New.grh_linear, `New.zeros_on_line_linear, `New.zeta_zeros_on_line_linear] do
    let deps := orbitDependencyClosure env root
    for bad in [`New.grh, `star_inequality, `eventually_primeError_le_rpow,
        `Data.integral_forms_long, `Data.heightLe_volume_rows, `Data.crude_rows,
        `Data.gridPeriod_climb] do
      if deps.contains bad then
        throwError "Unexpected original proof dependency: {root} -> {bad}"
    unless deps.contains `Data.gridPeriod_climb_linear do
      throwError "Missing linear witness proof in {root}"
    logInfo m!"Dependency audit passed: {root} ({deps.toArray.size} reachable constants)"
