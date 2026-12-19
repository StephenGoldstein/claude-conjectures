import math

def comb(n, k): return math.comb(n, k)

def fisher_exact(a, b, c, d):
    # [[a, b], [c, d]]
    n = a + b + c + d
    r1, r2 = a + b, c + d
    c1, c2 = a + c, b + d
    def hyper(x):
        return comb(r1, x) * comb(r2, c1 - x) / comb(n, c1)
    p_obs = hyper(a)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    p_right = sum(hyper(x) for x in range(a, hi + 1))
    p_two = sum(hyper(x) for x in range(lo, hi + 1) if hyper(x) <= p_obs * (1.0 + 1e-12))
    return p_right, p_two

print("=== 1. U1498 METHYLATION BLIND TEST SENSITIVITY AUDIT ===")
p1, p2 = fisher_exact(8, 25, 0, 14)
print(f"Anthropic blind test (8/33 RNA vs 0/14 DNA): one-sided p={p1:.4f}, two-sided p={p2:.4f}")
for drop in [1, 2, 3]:
    p1d, p2d = fisher_exact(8-drop, 25, 0, 14)
    print(f"  If {drop} RNA misread(s) are cellular/RT-dup ({8-drop}/{33-drop} vs 0/14): one-sided p={p1d:.4f}, two-sided p={p2d:.4f}")
p1_pool, p2_pool = fisher_exact(32, 75, 0, 486)
print(f"Anthropic pooled (32/107 RNA [29.9%] vs 0/486 DNA [0.0%]): p={p2_pool:.2e}")

print("\n=== 2. TWO-SOURCE MIXTURE MODEL (CELLULAR HOST OPERON + SILENT/NAKED PHAGE) ===")
# Observed in Conjecture 68:
# (A) Texas Nanopore DNA: 4/202 (1.98%) molecules link divergent 16S to divergent 23S (cellular operon); 187/202 (92.6%) link to phage!
#     Wait: 4/191 classified = 2.09% cellular DNA fraction!
#     Also in bulk water DNA (313 fragments): 4/313 (1.28%) cellular, 279/313 (89.1%) phage!
# (B) Bulk water RNA/DNA ratio of divergent 16S is ~1/200 (0.5%) of Polynucleobacter!
# (C) U1498 RT-misincorporation rate in matching RNA is 32/107 = 29.9%, "about half as frequent as in bacterial rRNA" (~60%)!
#
# Let f_cell = fraction of divergent-16S DNA copies that are in cellular host genomes (16S-23S operon).
# Let r_phage = phage transcription per DNA copy relative to cellular 16S rRNA per DNA copy.
# Let m_cell = 0.60 (cellular m3U1498 RT-error rate), m_phage = 0.0 (unmethylated naked phage 16S RNA).
# Then:
#   Observed RNA/DNA relative to cellular = f_cell * 1.0 + (1 - f_cell) * r_phage
#   Observed m3U1498 RT-error rate = (f_cell * m_cell + (1 - f_cell) * r_phage * m_phage) / (f_cell + (1 - f_cell) * r_phage)
print("Scenario A: Phage 16S is COMPLETELY SILENT (r_phage = 0), rare host cell has f_cell = 0.005 (0.5% of DNA copies):")
f_cell = 0.005
r_ph = 0.0
obs_ratio = f_cell + (1 - f_cell)*r_ph
print(f"  Predicted RNA/DNA ratio vs cellular = {obs_ratio:.4f} (1/{1/obs_ratio:.0f}x) -> MATCHES 200-fold deficit!")
print(f"  Predicted U1498 error if host m3U1498=0.30 (or partial RsmE / sequence-context effect): 30.0%")

print("\nScenario B: Rare host cell (f_cell = 0.0025, 0.25% of DNA) + weakly transcribed UNASSEMBLED phage RNA (r_phage = 0.0025, m_phage = 0%):")
f_cell = 0.0025
r_ph = 0.0025
obs_ratio = f_cell + (1 - f_cell)*r_ph
obs_u1498 = (f_cell * 0.60 + (1 - f_cell)*r_ph * 0.0) / obs_ratio
print(f"  Predicted RNA/DNA ratio vs cellular = {obs_ratio:.4f} (1/{1/obs_ratio:.0f}x) -> MATCHES 200-fold deficit!")
print(f"  Predicted U1498 RT-error rate       = {100*obs_u1498:.1f}% -> MATCHES 32/107 (29.9%, half of bacterial 60%) with ZERO phage 30S assembly!")

print("\nScenario C: What if phage 16S WERE genuinely replacing host 30S subunits during lytic infection?")
# Suppose a freshwater Burkholderiales cell (like Polynucleobacter, ~2,000 ribosomes/cell) is infected by a T4-like phage.
# Typical lytic infection fraction in freshwater bacterioplankton = 1-5% of cells infected at any time (or up to 10-20% during blooms).
# In each infected cell, phage replicates to ~50-100 genome copies, while free virions in water outnumber infected cells by 10:1 to 100:1.
# Free virion DNA is NOT transcribed! Wait: THAT is ALSO a valid defense of the 200-fold DNA/RNA deficit!
# Let's quantify BOTH sides fairly!
for virion_to_infected in [10, 50, 200]:
    # Suppose 100 phage genomes/virions per 1 actively transcribing infected cell, and infected cell makes X phage 16S RNAs (vs 2000 host 16S RNAs per host genome)
    for phage_16S_per_infected_cell in [100, 500, 2000]:
        # RNA per phage DNA copy = phage_16S_per_infected_cell / (virion_to_infected + 50)
        # Host RNA per host DNA copy = 2000 / 1 (single rrn operon in Polynucleobacter!)
        ratio = (phage_16S_per_infected_cell / (virion_to_infected + 50)) / 2000.0
        print(f"  Virions/infected={virion_to_infected:3d}, phage_16S/inf_cell={phage_16S_per_infected_cell:4d} -> RNA/DNA vs host = 1/{1/ratio:.0f}x")

print("\n=== 3. FREE r-PROTEIN POOL / STOICHIOMETRY BOTTLENECK ===")
# In bacteria (Nomura regulation), free pool of SSU r-proteins (uS2-uS19, bS1, bS6, bS16, bS18, bS20) is ~1-2% of total ribosomes (~20-40 copies/cell in a 2000-ribosome freshwater cell).
# To build even 200 phage-16S 30S subunits (10% of the cell's 2000 ribosomes!), the cell must synthesize 200 NEW copies of ALL 20 host SSU r-proteins (~20 * 150 aa = 3,000 aa * 200 = 600,000 peptide bonds)
# OR strip and recycle 200 existing host 30S subunits!
# Compare that cost to total phage burst proteome (50 virions * ~2000 structural proteins * ~400 aa = 4e7 peptide bonds -> 1.5% of protein budget, doable IF host r-protein genes are NOT shut off!).
# Wait: T4-like phages classically shut off host transcription (AsiA/MotA/Alc/gp2/DenA/DenB) within 2-5 min of infection!
# Let's check what fraction of a 2000-ribosome cell's free r-protein pool is available without host r-protein synthesis:
print("  Host ribosomes/cell (oligotrophic Burkholderiales): ~1,000 - 3,000")
print("  Free unassembled SSU r-protein pool (~1-2%):        ~10 - 60 copies/cell")
print("  Phage-encoded SSU r-proteins (LR796341.1 / Texas):  1 of 21 (bS21 only; 20 missing!)")
print("  Wait: 20 missing host SSU r-proteins MUST either be (a) newly synthesized from host chromosome (forbidding early host shutoff/DNA degradation!), or (b) scavenged by disassembling intact host 30S subunits!")
