# Missing-edit test protocol

The only discovery action in Grammar translates one H 0.12 Å along the local axis. No bond exchange is supplied. Start from collinear O–H···O with r = 0.98 Å and fixed O separation D. For x along that axis minimize the active branch of

    min((x−0.98)², (x−(D−0.98))² − Δ)
    Δ = (D−1.96) × (D−1.96−2b).

The two centers are stable when 0 < b < D−1.96. The crossing is at x = 0.98 + b. The second center is optimal when b < (D−1.96)/2. Use b = 0.08 and D = 2.72 and 2.88 Å in discovery. Freeze one supported rule. Learn only from unrelaxed-to-relaxed atom-mapped changes. Never pass the centers, desired edits, role names or energy function into induction.

Test D = 2.60, 2.80 and 3.00 Å with b = 0.08, 0.25 and 0.60 Å, a distant spectator, changed orientation, atom order and periodic representatives. Use the same parent per comparison. Compare the fixed kick, a stronger fixed 0.70 Å displacement, nearest aligned observed product measured from the original anchor (lower D wins ties), and learned replay. Record candidate edit validity, convergence to the alternate center, final gap to the exact optimum and best gap including the parent. Abstentions retain the parent and are reported separately. All arms are given the same site and orientation. Evaluate each deterministic cell once. No significance test.

Distinguish discovery of a missing graph edit from improved optimization. Require extraction and placement without naming the edit and full graph agreement to pass the mechanics check. Require lower mean best gap than both stronger controls before advancing an efficiency claim. These artificial wells test reachability, including a harmful case. They do not establish physical transfer or elementary pathways.
