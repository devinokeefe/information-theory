-- See SOURCE_CHECKS.md for the pinned version and commands.
import MIPRE

#print axioms MIPRE.gapCompressionCo
#print axioms MIPRE.gapCompressionCo_sound
#print axioms MIPRE.Repetition.tracialDensity
#print axioms CommutingRepetition.TraciallyEmbeddableCorrelation.exists_tracialStrategy
#print axioms MIPRE.Repetition.quantumValue_repeat_le
#print axioms MIPRE.Cost.selfUniversal
#print axioms MIPRE.Cost.selfClockedUniversal
#print axioms MIPRE.Cost.exists_semidecider
#print axioms MIPRE.Cost.halts_haltingReduction_iff
#print axioms MIPRE.Halting.descDecD_descOf
#print axioms MIPRE.Halting.halts_searchP_iff
#print axioms MIPRE.Halting.accepts_iff
#print axioms MIPRE.Halting.dec_cost_spec
#print axioms MIPRE.Halting.Vhalt_decider_cost
#print axioms MIPRE.Halting.polyBounded_WZ
#print axioms MIPRE.Halting.wrapCoreCost_le_WZ
#print axioms MIPRE.Halting.Lam0_spec
#print axioms MIPRE.Halting.decBuild_apply
#print axioms MIPRE.Halting.halting_paper

#check MIPRE.GapCompression.completeness MIPRE.gapCompressionCo
#check MIPRE.GapCompression.soundness MIPRE.gapCompressionCo
#check MIPRE.gapCompressionCo_sound
#check MIPRE.Halting.Lam0_spec
#check MIPRE.Halting.accepts_iff
#check MIPRE.Halting.halting_paper

namespace InputProjection
open MIPRE MIPRE.Cost MIPRE.Halting

-- The description stores the first machine as a literal subtree.
def readLiteral (z : Data) : Data :=
  let kd := z.right.right
  let fd := kd.right.right.right.right.right.right.right.right.left.right.right
  let md := fd.right.left.right.right.right.left.right
  md.right.left.right.left.right

set_option maxHeartbeats 3000000 in
theorem recoverTag (G : GapCompression) (U : UniversalMachine)
    (UT : ClockedUniversalMachine) (S' P : Prog) (w : BitStr) (lam : ℕ) :
    readLiteral (descDecD (descOf lam (dec G U UT S' (haltingReduction P w) lam))) =
      encode w := by
  rw [descDecD_descOf]
  rfl

#print axioms InputProjection.recoverTag
end InputProjection
