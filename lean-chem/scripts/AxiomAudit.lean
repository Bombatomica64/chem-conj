/-
# Whole-library axiom audit

Not part of the Lake library. After `lake build`, from the package whose oleans you
want to audit:

```
lake env lean --run scripts/AxiomAudit.lean LeanChem
cd bridge && lake env lean --run ../scripts/AxiomAudit.lean LeanChemLieb
```

The argument is the root module to import (`LeanChem` or `LeanChemLieb`). The script
then checks every declaration defined in a `LeanChem*` or `LeanChemLieb*` module,
together with every declaration in the `LeanChem` or `LeanChemLieb` namespace. That
covers the bridge theorems (`LeanChem.Benzenoid.*`) and the `SimpleGraph` extensions
proved in this repository.

It fails if any of those declarations transitively depends on an axiom outside
`{propext, Classical.choice, Quot.sound}`. `sorry` and `admit` are the axiom `sorryAx`,
and `native_decide` contributes `Lean.ofReduceBool` and `Lean.trustCompiler`, so both
are rejected. A declaration that is itself an `axiom` is rejected the same way.
-/

import Lean

open Lean

/-- The only axioms a declaration in this repository may use. -/
def isAllowedAxiom (n : Name) : Bool :=
  n == `propext || n == `Classical.choice || n == `Quot.sound

def nameRoot (n : Name) : Name :=
  match n.components.head? with
  | some r => r
  | none => n

def moduleOf? (env : Environment) (n : Name) : Option Name :=
  env.getModuleIdxFor? n >>= fun idx => env.header.moduleNames[idx.toNat]?

def isLibraryModule (m : Name) : Bool :=
  let r := nameRoot m
  r == `LeanChem || r == `LeanChemLieb

/-- Declarations of this repository: our namespaces, and anything defined in our modules. -/
def isLibraryDecl (env : Environment) (n : Name) : Bool :=
  isLibraryModule n ||
    match moduleOf? env n with
    | some m => isLibraryModule m
    | none => false

def pushConsts (acc : Array Name) (e : Expr) : Array Name :=
  e.getUsedConstants.foldl (init := acc) fun a n => a.push n

/-- Constants a declaration refers to directly, including inductive constructors. -/
def immediateConsts (ci : ConstantInfo) : Array Name := Id.run do
  let mut acc : Array Name := #[]
  match ci with
  | .axiomInfo v => acc := pushConsts acc v.type
  | .defnInfo v => acc := pushConsts acc v.type; acc := pushConsts acc v.value
  | .thmInfo v => acc := pushConsts acc v.type; acc := pushConsts acc v.value
  | .opaqueInfo v => acc := pushConsts acc v.type; acc := pushConsts acc v.value
  | .quotInfo _ => pure ()
  | .ctorInfo v => acc := pushConsts acc v.type
  | .recInfo v => acc := pushConsts acc v.type
  | .inductInfo v =>
      acc := pushConsts acc v.type
      for c in v.ctors do
        acc := acc.push c
  return acc

def dedupNames (a : Array Name) : Array Name := Id.run do
  let mut seen : NameMap Unit := {}
  let mut out : Array Name := #[]
  for n in a do
    if (seen.find? n).isSome then
      continue
    seen := seen.insert n ()
    out := out.push n
  return out

abbrev AxCache := NameMap (Array Name)

/-- Memoized transitive axioms of `c`. The empty sentinel breaks cycles. Proof
dependencies are a DAG aside from inductive/constructor cycles, which do not carry
`sorryAx` or the other disallowed axioms. -/
partial def axiomSet (env : Environment) (c : Name) : StateM AxCache (Array Name) := do
  if let some axs := (← get).find? c then
    return axs
  modify fun cache => cache.insert c #[]
  let result ←
    match env.find? c with
    | none => pure (#[] : Array Name)
    | some ci =>
      let mut acc : Array Name := #[]
      if let .axiomInfo _ := ci then
        acc := acc.push c
      for d in immediateConsts ci do
        if d == c then
          continue
        acc := acc ++ (← axiomSet env d)
      pure (dedupNames acc)
  modify fun cache => cache.insert c result
  return result

unsafe def main (args : List String) : IO UInt32 := do
  let rootStr := args.head?.getD "LeanChem"
  let root := rootStr.toName
  initSearchPath (← findSysroot)
  let env ← importModules #[{ module := root }] {}
  -- See private proof bodies. The default exporting view can hide them.
  let env := env.setExporting false
  let rootsRef ← IO.mkRef (#[] : Array Name)
  env.constants.forM fun n _ => do
    if isLibraryDecl env n then
      rootsRef.modify (·.push n)
  let roots ← rootsRef.get
  if roots.isEmpty then
    IO.eprintln s!"axiom audit: no LeanChem or LeanChemLieb declarations found after importing {rootStr}"
    return 1
  let mut cache : AxCache := {}
  let mut failures : Array String := #[]
  let mut sorries : Array Name := #[]
  let mut used : Array Name := #[]
  for n in roots do
    let (axs, cache') := (axiomSet env n).run cache
    cache := cache'
    for a in axs do
      used := used.push a
      if !isAllowedAxiom a then
        failures := failures.push s!"{n}: {a}"
        if a == `sorryAx then
          sorries := sorries.push n
  let usedArr := dedupNames used
  IO.println s!"axiom audit: checked {roots.size} declarations after importing {rootStr}"
  IO.println s!"axioms used: {usedArr}"
  if !sorries.isEmpty then
    IO.eprintln s!"sorry: {dedupNames sorries}"
  if !failures.isEmpty then
    IO.eprintln s!"disallowed axioms ({failures.size}):"
    let shown := min 40 failures.size
    for i in [:shown] do
      IO.eprintln s!"  {failures[i]!}"
    if failures.size > shown then
      IO.eprintln s!"  ... {failures.size - shown} more"
    return 1
  -- An empty set means the walker never saw a proof body. This library's classical
  -- proofs use at least one of the three standard axioms, so refuse to report success.
  if usedArr.isEmpty then
    IO.eprintln "axiom audit: no axioms were found. Proof bodies were not visible, so this is not a successful audit."
    return 1
  for a in usedArr do
    if !isAllowedAxiom a then
      IO.eprintln s!"axiom audit: internal error, disallowed axiom {a} was not reported"
      return 1
  IO.println "axiom audit: ok (only propext, Classical.choice, Quot.sound; no sorryAx)"
  return 0
