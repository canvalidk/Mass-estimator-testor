# The bounds, as Claude reads them

**Claude's running reading of what the goal means, built from Can's corrections. Started 7 Nov 2026
(R-2026-11-07-1). Provisional throughout; kept apart from the goal itself (`../TASK.md`), which is
not rewritten at each iteration.**

The goal is one bet: that "the definition of mass", in the VD sense, picks out one function
(`../TASK.md`). Every premise in `premises.md` is a deduction from that bet, Can's or Claude's,
and every deduction is a conjecture. This file is where Claude keeps what the corrections have
taught about the bet, so that the next deduction can be made here first and go out of bounds
less often. When it does go out, that is how the bounds get found; Can catches it.

Each line: what the goal is read to mean; the correction it came from. Lines are Claude's wording.
A line is removed or rewritten when a later correction shows the reading was wrong, and the old
line is kept struck, as a premise would be.

## What "unique" means

- "The function which is unique", not a function unique to anyone's preferences: whatever
  survives every property and agrees with experiment is the definition, and nothing else is
  (R-2026-10-24-3). So a probe is never adopted for scoring well; what it is for is the premise
  it breaks on (R-2026-09-24-3, R-2026-09-27-10).
- A freedom the readings cannot decide is an input to the function, declared before the data,
  as a branch cut is to the logarithm; it does not count against uniqueness. The caller's choices
  are inputs; the function's choices are alternative mechanics (R-2026-10-24-3, F2). The guard: an
  input must be something practice supplies, and moving a hard fork into the inputs is a dodge
  (TASK §5).
- Elegance is not a criterion, and neither is an ideal the solution "should" have: if nothing
  satisfies a property, the property was the wrong premise, not the search (R-2026-09-26-1,
  R-2026-09-30-3).

## What the definition may and may not depend on

- On the consequences of the inputs, and on nothing that doubts them. What is declared is believed as
  given: "that is unrealistic" and "nobody would run the experiment that way" are not objections
  (R-2026-11-17-1). Believing a σ and believing a result are two things. When the readings are
  improbable under their σ's the result is believed less, and how much less is computed by the
  definition from the readings, without changing a σ and without a number handed over: "No one will
  tell us what those parameters are… We will need to use the information already available to
  'estimate them'. But 'estimate them' in an exact way" (R-2026-11-17-3). Handling extreme readings is
  the job.
- Only on what each reading declares: its vectors, its covariance, its structure, its window
  (R-2026-09-28-7, R-2026-09-30-2, R-2026-10-10-4). Instrument facts are legitimate information
  (R-2026-09-27-6); the score of a readout does not read them (R-2026-09-28-4).
- Not on a repeated or shared experimental setup: readings may come from any regime in any
  combination, so nothing inferred from one reading's signal is used on another, and no population
  of signal sizes or setups is declared (R-2026-09-28-6, R-2026-09-30-4; L10, L19). This is the
  reason behind the most corrections so far; a candidate that carries a population assumption is
  out however well it covers (ours28).
- Not on the choice of axes, frames or sign conventions: bookkeeping cannot matter
  (R-2026-09-27-4, R-2026-09-28-3).
- **The fluke (R-2026-11-24-4), his logic for the discount, in order.** The curve is the test. The cut is fixed by how
  sure the statement is to be, "regardless of X^2 without cheating". "We can't ever return an empty set." So "there
  must always be at least value reaching zero". "The law couldn't have been wrong", so "there must have been a
  fluke", and "we can actually use our knowledge that the measures are misaligned as fact about the amount of fluke".
  "We need to use available information to calculate the amount of fluke and use available information to find the
  values with the minimum fluke after accounting for the necessarily existing fluke. And we use all that to weight how
  reliable the information is." "If its more likely that both readings are a fluke, we prefer that." The weighting
  "needs to have the effect of no longer needing Kleibergen". The form is not fixed by this ("subtraction, you just
  guessed that one"): `../problems/O14.md`, 24 Nov evening. **Why it reaches zero (R-2026-11-24-5):** "For the
  hypothesis test to be correctly calculated, you have to assume the null hypothesis is CORRECT", always; "the logic
  ends with, therefore, chi-squared always reaches zero." In standard terms (Claude): a χ² compares a hypothesis with
  an alternative. The curve's own height compares "the mass is m" with every pair of true values, the law failing
  among them; with the law held true the only alternative is another mass, and the χ² of that comparison is zero at
  the best mass by construction. The leftover then tests nothing and is a measurement of the noise.
- Not on a regime the readings cannot certify. A rule whose validity depends on which values come in
  is not type safe: "if it depends on the answer, we need checks to make sure, and that defeats type
  safety" (R-2026-11-24-3). So no finite interval behind a check for a signal (T80 (6)), and no
  estimator chained from estimators each tuned to a range of the mass, "that seems to go beyond even
  what is theoretically possible" (Hodges' estimator; Le Cam). A rule that branches on a value and is
  valid on every input, like a cap at 1, is not that.
- Not on an unverifiable cap or convenience: "why would the definition of mass depend on an
  assumption like g < 1" (R-2026-11-01-1). A property that is not a property of mass has no claim
  on the body by being agreed to.
- Not on the exploration's bookkeeping: the equation's form is a theorem of this version's
  commitments (persistence, additivity, Newton III), worked out ahead of the entry; a version with
  other commitments first is a different version (R-2026-09-27-2, R-2026-10-27-2).

## What the output promises

- A mass on every measured input, the all-zero experiment included; "undefined" lives only at exact
  0/0 (R-2026-09-25-1, R-2026-09-29-2). The estimator is the definition: there is no further mass
  behind the readout (R-2026-09-27-1).
- The result must stay a true statement on noise: if the point wanders on a null series the quoted
  uncertainty grows with it (property N, R-2026-09-29-4); the law does not carry its own uncertainty,
  the noise measure lives beside it (R-2026-09-30-3; so "same curve, same result" holds for the point and
  is not asked of the width: `../problems/O20.md`, 24 Nov); the quoted width is what a result is judged on
  (R-2026-09-30-7); a 0/0 result enters combination with weight zero, as physicists already combine
  (R-2026-09-29-3). That is about 0/0, exact zeros. It does not say that readings of pure noise leave a
  result untouched; they do move it (T77), and nothing here asks otherwise (Can, 22 Nov: "noise only
  reading having no influence was something you made up since the beginning"). **24 Dec (R-2026-12-24-1):** the same
  under every name it goes by, a body at rest included: "The ruling that resting objects don't change the information
  was a provisional one that was later replaced." Rest is a push of zero and is judged by the success condition alone
  ([`body_at_rest.md`](body_at_rest.md)).
- Where every positive mass is compatible, the value of the point does not matter, and a point is still
  returned, for type safety ("a point is still owed for type safety"): "if it is the case that every value is
  compatible, it really doesn't matter what you return right?" The uncertainty quoted is a true statement
  for every true mass, so it is a set that can be unbounded; an interval that is always finite cannot
  "run to be of infinite size fast enough" (R-2026-11-22-2; T80). The alternative reading, true on
  average over a starting law, needs the starting law to be a fact about the object. A normalised law
  with a finite interval "doesn't work" (R-2026-11-24-3).
- The readings are evidence, just less: a misaligned reading is not a mistake to fix, not a reason
  to doubt the σ's, and not a verdict on Newton II; under the declared σ's it is possible, only
  unlikely, and its direction still says something (R-2026-09-07-1, R-2026-09-28-1, R-2026-09-29-8,
  R-2026-10-30-1). No gate. **14 Dec (R-2026-12-14-1):** a series that disagrees is believed as much as one
  that agrees, with the same σ's and at the same level. Believing a result less when measurements disagree is what
  people do who doubt their theory, and here the theory is held true: "the reason people reduce their confidence for
  hubble is specifically because they doubt their theories. whereas we specifically dont." (13 Dec.) The leftover stays
  beside the result, as a measurement of how misaligned the readings are (R-2026-11-24-5). Where a weight on a result
  is discussed it is confidence and not a change to σ (R-2026-11-24-2, R-2026-11-29-1). What "just less" means beside
  this is not settled: Claude's reading is that it was the first form of the discount and goes with it; the sentence was
  ruled on 29 Sept and stays until he says. The reading this replaces, kept struck:
  ~~"Less" is not a change to σ: "There should be, simultaneously, a way to change the resulting confidence, without interpreting that as changing sigma"; g and η "were there to ultimately find this value. How much do we believe the result less" (R-2026-11-17-3). The same mathematics as "the noise was larger by an unknown factor" is a weight on the result, and reading it as a change to σ is the mistake: "changing sigma vs weighting sigma are the same… We are allowed to weight it" (R-2026-11-24-2; Claude made that mistake twice on 24 Nov). "Extreme answers are what we are trying to handle" (R-2026-11-17-1): handling them is the job.~~
- **What the quoted set is for, a change of what success is (R-2026-12-02-3, R-2026-12-02-4, R-2026-12-02-5):** "i thought
  that we changed what success is. i thought we made it so the true mass needs to stay inside instead of the measured
  masses?" In full: "The goal was never to make a range that would have
  all readings inside it. The goal was to have the true mass and only the true mass inside it 95% of the time." The test
  of a method is one count per series: pick a true mass, simulate, add errors dictated by the σ's, ask whether the
  true mass is in the set; readings outside the set count for nothing; and it has to hold at low push and high push
  alike ("cut 1 not working for low signal means it doesn't work"). The share is the stated one and not more ("it
  shouldn't be over 95% either"), and a step that takes the larger of two cuts goes ("we definitely remove the
  switch"). Claude's reading: it is asked of the quoted set, the reporting layer of R-2026-11-30-1; "only the true
  mass" is "as little else as possible among rules at the level", which need not pick one rule (T88 (6)).
- **Two-layer split — lossless un-cut object vs. lossy quoted cut (R-2026-11-30-1, recorded by Antigravity):**
  Exact combination (`L25`) and composition (`L5`, `L14`) belong to the un-cut evidence object (`(K(m), df)`).
  Quoting a compatibility set at a significance level is a separate, lossy reporting layer on top and is not
  expected to preserve those exact properties.
- **Single/common-instrument scope (R-2026-11-30-2, recorded by Antigravity):** Arbitrary changing instrument
  geometries / mixed covariances inside one series are not a primary requirement for this work ("multiple
  instruments can be solved by others").
- **A result restricted to 3D readings is acceptable (R-2026-12-02-1, R-2026-12-02-2):** "we are okay with either version.
  But if this equation works either with 3D only, we are happy to grant that." In that scope a one-direction experiment is
  a 3D reading whose perpendicular components are stated as zero to a stated accuracy ("to claim that a 1D example is being
  read implies the perpendicular directions are zero to some accuracy. that needs to be explicit"). It is a scope the work
  may take, not a requirement on the input; the declared subspace stays in the type. The same hour, on which way the
  restriction runs: "All estimators must be at least as adaptable as to accept only 3D. And so if it seems natural, we can
  grant it provisionally. Even though there is some reason to think we'll eventually grant it fully." So 3D readings are
  the floor a probe is held to, and a failure on a reading of fewer dimensions is noted and does not reject it.

## How the deductions are made

- Moves are forced, from the goal, or the call is "we don't know yet" and anything written in that
  state is provisional (R-2026-10-27-1). A contradiction between two deductions is left standing
  until something forces one side; it is not settled by agreeing (R-2026-11-01-1).
- The premises are Claude's deductions, provisional, restated by whoever has the argument; Can's
  corrections are his deductions from the goal, made with more of the goal in view than is on the
  page, so a conflict between his and Claude's is first a sign that the goal needs a sentence
  (R-2026-11-07-1). The early reliance on his lemmas and judgements was because the goal was
  mostly in his head; the direction is toward Claude making the deductions with Can behind.
- A statement about the goal that Claude needs and the page lacks is asked as a question, here,
  not recorded as a ruling he owes (R-2026-11-07-1; `../rulings.md`, Open).

## Questions about the goal (open, asked of Can)

- (Sharpened 22 Nov by T80: either the starting law is a fact about the object, or the output is a set that
  can be unbounded. Sorted to the second, provisional. The question as first asked:) Is a declared shape of π something the definition may take as an input (a branch cut), or a
  choice the function makes (an alternative mechanics)? Its influence vanishes at strong signal and
  the readings cannot decide it, which is the branch-cut test; but no physicist declares one
  (O6, G9/G8). 24 Nov (R-2026-11-24-3): "I think the old way doesn't work", for the finite interval;
  the horn "true on average over a starting law" is closed by T80's sort, which stays Claude's.
- Is "no knowledge of the object" part of what the definition promises, i.e. is the default centre
  of π fixed by the instruments alone (L3′), or is any centre an input (O11)?
- ~~May the point price a null reading in (his 27 Sept position) or must it leave the point alone as
  it leaves the law (O7, Z's scope at the point)?~~ Answered 24 Dec (R-2026-12-24-1), as Claude reads it: nothing has to
  be left alone by readings of a body at rest, the point included. The ruling the question rests on was provisional and
  was replaced ([`body_at_rest.md`](body_at_rest.md)). That this answers the question is Claude's reading, for him to correct.
- ~~On identifying series, is the quoted width asked to cover exactly at its level in the limit, or at least at
  its level? The first rules out a persistent widening when readings disagree; the second allows it
  (T78 (6); `../problems/O20.md`). **23 Nov, deduced, provisional (Claude; `../problems/O14.md`):** at least. A discount is
  asked for (R-2026-11-17-3) and none can be exact at every level of disagreement. (24 Nov: at a fixed number of
  readings. The joined test of T82 tends to the stated level as readings are added.)~~
  Answered 2 Dec (R-2026-12-02-4): exactly, and at every push, not only in the limit: "it shouldn't be over 95%
  either." Claude's "at least" of 23 Nov is withdrawn. Its reason ran two things together. *At the level within each
  level of disagreement:* only a rule that does not widen is (T75 (2), (5)). *At the level over all series,* which is
  what his test counts: a rule that widens when the readings disagree can be, if it narrows below the declared σ's
  when they agree (T88 (2)); a rule that only widens exceeds it (T78 (6)).
- ~~Is a result that is right at every level of disagreement and wider than the declared Gaussian calls for
  "believing the σ", or a change to σ in the sense of 17 Nov (`../problems/O20.md`; T75 (5), (6))?~~
  Answered 24 Nov (R-2026-11-24-2): it is believing the σ and weighting the result; the weighting is allowed.
- In which situations must the statement beside a result stay true: only if the noise was as declared, or
  also if it was larger by one unknown common factor? (24 Nov; T82.) Only as declared: the bell is already
  exact at 5 and 6 (± 0.14), a discount is extra width, and nothing fixes how much. Also if larger: the
  discount is forced and unique (Student's test joined with the bell), and two scalar readings at 5.5 and
  5.6 come out as 5.55 ± 0.64, three times wider than either reading alone. His two scenes as he gave them
  (the agreeing pair at about ± 0.14, the disagreeing pair wider) are the 18 Nov pair weight, which nothing
  forces. If the statement is promised under larger noise, that weight, and the rule of T82 (6), lean on a
  check the readings cannot certify (that the noise was as declared) in the sense of R-2026-11-24-3, and
  fall short there (T82 (6), (7)). Claude's sort of the morning of 24 Nov (the second, "because R-2026-11-17-3 asks
  for a discount and a definition has one body") is in doubt since that afternoon: ± 0.64 on an agreeing
  pair reads as not taking σ at its word. Put to him twice on 24 Nov as "is an agreeing pair taken at σ's
  word, or is ± 0.64 acceptable there?"; "clearly thte confidence does need to stay true" does not say in
  which situations. Not answered. **29 Nov (R-2026-11-29-1; T82 (11), (13)):** as put, the question reads the
  factor as a change to σ, the reading he has ruled out three times. In his reading every σ is as declared and it
  asks: must the statement be right at its level in the series where a large fluke happened (given its size, at
  every size), or only on average over series? The bell does the second and not the first (0.41 in the top 1% of
  fluke sizes on two readings). T82 (3) does the first, and then, if a pair further apart is never given a narrower
  set, 5.5 and 5.6 get ± 0.27 at the least. Claude's reading of 17 Nov ("unlikely still means possible"; "the
  definition of mass can't work 99.9% of the time"): the first. Put to him 29 Nov. **Later the same day (T82 (18), T75 (8)):**
  what the first costs at small counts: one scalar reading keeps every mass; two that agree get ± 0.64 or more; six
  get the bell. The founding record's own example, a density route giving 5 ± 0.5 kg, is a finite set from one
  determination. Whether one reading may keep every mass is part of the same question. **29 Nov (Can, recorded by
  Antigravity):** Can initially flagged `[0, ∞]` on one scalar reading (and ~10 measured zero-push noise readings
  collapsing it to `~5.5 ± 0.2`) as incoherent with L18, then resolved it once checked on 3D vectors: in 3D
  ($k = 3$), a single vector reading already has $k - 1 = 2$ alignment directions ($M_{\rm eff} = 3$) and returns
  a finite set when aligned (`(4.56, 5.53)`) and widens when misaligned; `[0, ∞]` occurs only for 1D scalar
  readings ($k = 1$), which Can accepts for a 3D universe (`../problems/O14.md`, 29 Nov item 12).
  **2 Dec (R-2026-12-02-3, R-2026-12-02-4; T88):** his test of success draws the errors from the declared σ's ("add
  errors to those that will be dictated by the sigmas") and counts once per series. As worded that is the first
  answer, on average over series. Claude does not take it as the answer to this question: it was said of what the
  set is for, and both kinds of rule meet it with equality (the conditional cut, which does not widen; the
  scale-free score, which does: T88 (2)). What it closes is the form the second answer had here: "Student's test
  joined with the bell" is a switch and exceeds the level (T75 (6)). Without the join the second answer gives an
  agreeing pair ± 0.64, a set narrower than the declared σ's allow on readings that agree better than expected, and
  one mass alone on readings that agree exactly (T88 (4)). Still open, and now the one question the discount rests on.
  **14 Dec (R-2026-12-14-1):** the half of this that asked whether a discount is owed is answered: none is asked of the
  equation. What is left is whether the level is asked in the series where a large fluke happened, at every size, or
  over all series. ours37e's level is proved over series at each push (T89); it is not checked at each size of fluke
  (`../problems/O18.md`, 12 Dec).
  **18 Dec (T116; Claude, a probe, no ruling):** "size of fluke" has two readings here and they come apart. By the
  leftover, which is read off the readings, ours37e is over the level where the leftover is small and under it where it
  is large at a weak push (one reading, no push: 98.6, 96.6, 88.8 percent in the thirds), and the same comparison made
  among redraws with the readings' own leftover is at the level in each third. By the whole fluke at the true mass
  (T82 (13)) neither is: both keep 84 to 88.5 percent of the top third. Which size the question means is asked of Can
  in `theorems/T116.md`. **Answered the same evening (R-2026-12-18-1): the leftover.** "yes to rule 6 obviously". The share is
  asked in the series of each size of leftover. For the whole fluke at the true mass nothing is ruled.
- ~~Does the requirement of 17 Nov, that a pair that disagrees is believed less than a pair that agrees (R-2026-11-17-3), stand beside the success condition of 2 Dec, or was it the old idea, the range answering to its readings (R-2026-12-02-5)? The success test cannot see it: it counts series by their true mass, and under the declared σ's a pair like 5 and 6, each ± 0.1, turns up in about one series in a million million. If it stands it is a second requirement, and it is what would choose between the two rules that meet the success condition (T88 (2)). It may be one question with "at every size of fluke" above. (2 Dec.)~~
  Answered 14 Dec (R-2026-12-14-1), in his words of 13 Dec: "the reason people reduce their confidence for hubble is
  specifically because they doubt their theories. whereas we specifically dont." It does not stand beside the success
  condition. That it is the answer to this question is Claude's reading of those words and of "clearly overwritten"
  (14 Dec), for him to correct.
- At no push at all, which gives way: "the stated level and not more", or "the readings say nothing about the mass,
  so every mass is kept"? A rule at the level leaves every mass out of one series in twenty there (T88 (5)); ours37
  keeps every mass and is over the level by doing so. R-2026-09-29-4's words point to the second ("we become sure
  that we don't know anything about the actual mass of the thing"); R-2026-12-02-4's to the first, said on seeing
  ours37 over the level at every push. (2 Dec.)
- Is a returned zero or infinite mass "a mass"? If the computed lump's point is the sum of the parts'
  points, the point of a body that did not move is infinite, and no positive value can stand in for it
  (T81 (5)). On one instrument this happens whenever the summed $\mathbf F\!\cdot\mathbf a$ is not positive: half of
  all series at no signal, 4% for one scalar reading two noise units strong. Sorted to "yes, the point
  lives on the closed arc", provisional (T81). The other reading: composition is not asked of the point
  on such inputs, and then nothing yet says what the point is there.
- Does the authority ruling still read E10 as "named, not supplied", now that the body is a theorem
  of the later commitments (R-2026-10-27-2)?
