# Marker Gene Database

The marker database ships in the repository at `data/db/D1_marker/` (the
bundled **marker** layer) and is materialized into the runtime database root
(default `~/.local/share/gside/db/D1_marker/`). It powers the default
`-m marker` identification and ships **two databases**:

- `default` — 48 rules over 199 curated marker sequences;
- `cpin` — 34 additional CPIN rules over 62 sequences, declaring
  `extends: default`, so selecting `-d cpin` runs both databases together.

gside is a species-identification engine: every reference is anchored to a
verifiable NCBI/RefSeq accession and was validated by blast against its
reference genome and, where available, a 100-genome real-world panel.
The bundled `default` species labels follow current NCBI taxon names (for
example `Mycoplasmoides_pneumoniae` and `Parahaemophilus_parainfluenzae`; the
`cpin` extension intentionally retains its identification-network/reporting
labels).
Sub-species typing is gspec's job — the V. cholerae O1/O139 serogroup database
lives there (`gspec screen --db vc_serogroup`). Shigella follows the same pattern:
gside reports a species (`Shigella_flexneri`, `Shigella_sonnei`,
`Shigella_dysenteriae`, `Shigella_boydii`) from a minimal complement of
ShigaTyper group markers (`Sf6_wzx`, `Ss_methylase`/`cadA`,
`Sb13`/`Sb16` wzx/`heparinase`, `Sd5`/`Sd7`/`Sd11` wzx, and the split `ipaH`
fragments) anchored by `ipaH`; otherwise it falls back to the `Shigella` genus
(ipaH-positive, lacY-negative; uidA is not required) and points at gspec for
serotype typing. Serotype
sub-rules/POAC markers stay in gspec `shi_sero`, so the two databases are
complementary rather than duplicate. Species-level O-antigen rules do not
exclude lacY, matching gspec's resolution for naturally lacY-positive serotypes
such as *S. boydii* 9/15; lacY only guards the genus fallback so EIEC without a
group marker stays *E. coli*.

For a user-provided marker database, see
[Custom marker databases](custom-databases.md). The algorithm is the same;
only the FASTA/rules change.

## Bundled databases

| Database | Directory | Rules | Marker sequences | Scope |
|---|---|---|---|---|
| `default` | `D1_marker/default` | 48 | 199 | Common enteric, respiratory and natural-focus pathogens |
| `cpin` | `D1_marker/cpin` | 34 | 62 | CPIN select agents, uncommon bacteria, and 13 fungal ITS barcodes |

`cpin` is additive, not a replacement: its `metadata.yaml` declares
`extends: default`, so `-d cpin` and `-d default -d cpin` are equivalent and
cover **82 rule labels** in total. Run `-d default` (or omit `-d`) for the base
database only. See [Custom databases](custom-databases.md) for the `extends`
semantics.

## How marker identification works

**FASTA**: the path below. **FASTQ**: gseek maps reads to the same
`markers.fasta` (minimap2 `-x sr` for short reads / `-x map-ont` for long by
default; `GSIDE_READ_ALIGNER` can select `bwa-mem2` or `bowtie2`), per-gene
breadth is the union of the covered reference intervals, and the identity and
rule thresholds are identical. Reads only need ~1x genome coverage; see
[Identification Modes](modes.md#l1-marker-target-gene-combination).

1. gseek runs `blastn` against `markers.fasta` (evalue 1e-10, word size 20);
   the index is built once and cached.
2. Hits pass the global thresholds: identity >= 85% and coverage >= 60%; the
   best hit per gene is selected **among passing hits**, so a short
   high-identity fragment cannot displace a full-length match.
3. The best hit per gene feeds the species rules: a rule fires when enough of
   its genes (`min_hits`) match at `min_identity` or better; the rule with the
   most matched genes wins.
4. Mean identity of matched genes >= 90% reports **high** confidence,
   otherwise **medium**; near-threshold marker calls suggest an ANI recheck.

See [Marker Rules](../reference/marker-rules.md) for the rule-file format and
[Identification Modes](modes.md) for how marker results arbitrate
against ANI methods.

## Gene roles

| Role | Meaning | `default` | `cpin` |
|---|---|---|---|
| `primary` | Species-defining marker; a rule's `genes` draw from these | 150 | 48 |
| `confirm` | Corroborating evidence reported alongside the verdict | 26 | 4 |
| `typing` | Subtype/toxin-type reporting (e.g. BoNT serotypes) | 3 | 0 |
| `virulence` | Virulence/toxigenicity reporting; never gates the species call | 2 | 0 |
| `control` | Single-copy reads-mode depth controls; never rule genes | 18 | 10 |

## Gene inventory

### default database (199 sequences)

| Gene | Role | Reference |
|---|---|---|
| `ail` | primary | NC_008800.1:2007722-2008258 attachment invasion locus ail, pathogenic-bioserotype marker [Yersinia enterocolitica 8081] |
| `asst` | primary | NC_015761.1:34270-35988 aryl-sulfate sulfotransferase [Salmonella bongori NCTC 12419] |
| `ba5345` | primary | CP009981.1:4873800-4874400 lambdaBa03 prophage chromosomal marker BA_5345 [Bacillus anthracis Ames BA1004] |
| `bonta` | primary | NC_009495.1:909709-913599 botulinum neurotoxin type A1 [Clostridium botulinum ATCC 3502] |
| `bontc` | primary | D90210.1&rettype=fasta botulinum neurotoxin type C1 [Clostridium botulinum phage c-st] |
| `bontd` | primary | X54254.1:1-3870 botulinum neurotoxin type D [Clostridium botulinum] |
| `bontf` | primary | NZ_CP013710.1:158109-161942 botulinum neurotoxin subtype F5 [Clostridium botulinum F634] |
| `btub-yp` | primary | NC_003143.1:4391024-4392901 TonB-dependent vitamin B12 receptor BtuB, chromosomal marker [Yersinia pestis CO92] |
| `cada` | primary | ShigaTyper:ShigellaRef5 cadA [Shigella] |
| `cadf` | primary | GCF_000009085.1 cadf [Campylobacter jejuni] |
| `caf1` | primary | X13880.1 F1 capsule antigen caf1 [Yersinia pestis] |
| `ceue` | primary | GCF_009730395.1 ceue [Campylobacter coli] |
| `cfb` | primary | PP475782.1 CAMP factor cfb [Streptococcus agalactiae] |
| `cpa` | primary | PV804807.1 phospholipase C alpha toxin (cpa/plc) [Clostridium perfringens] |
| `ctra` | primary | AY336258.1 outer membrane protein ctrA [Neisseria meningitidis] |
| `cupin-bp` | primary | NZ_CP025371.1:2754528-2755208 cupin domain-containing protein, chromosomal species marker [Bordetella pertussis] |
| `ddl-ef` | primary | QB064932.1 D-alanine-D-alanine ligase ddl [Enterococcus faecalis] |
| `ddl-efm` | primary | PZ904265.1 D-alanine-D-alanine ligase ddl [Enterococcus faecium] |
| `eacf` | primary | CP099906.1:3631386-3634232 intimin eae [Escherichia albertii] |
| `ecfx` | primary | NC_002516.2:169361-169906 ECF subfamily sigma-70 factor ecfX/PA0149 [Pseudomonas aeruginosa] |
| `gdh` | primary | MT542692.1 glutamate dehydrogenase gdh [Streptococcus suis] |
| `glgb-bp` | primary | NZ_AP028077.1:1548836-1551052 GlgB 1,4-alpha-glucan branching enzyme (species anchor); 99.6-100% identity in 100 clinical B. pseudomallei genomes; nearest cross B. thailandensis 73.3%, B. cepacia 82.5% |
| `glk-ye` | primary | NC_008800.1:412574-413737 glycerate kinase, chromosomal species anchor [Yersinia enterocolitica 8081] |
| `gyrb-cf` | primary | GCF_011064845.1:G4551_RS00020 ref locus |
| `gyrb-mp` | primary | NZ_LR214945.1:810714-812666 DNA topoisomerase subunit B, second chromosomal marker [Mycoplasmoides pneumoniae NCTC10119] |
| `gyrb-ps` | primary | AB015801.1 DNA gyrase subunit B [Plesiomonas shigelloides] |
| `heparinase` | primary | ShigaTyper:ShigellaRef5 heparinase [Shigella] |
| `hipo` | primary | GCF_000009085.1 hipo [Campylobacter jejuni] |
| `hly` | primary | M24199.1 listeriolysin O hly [Listeria monocytogenes] |
| `hpd` | primary | U32723.1 hemoglobin-binding protein D [Haemophilus influenzae] |
| `inva` | primary | M90846.1 invasion protein A [Salmonella enterica] |
| `ipah` | primary | NC_004851.1:182187-182294 invasion plasmid antigen H ipaH conserved amplicon [Shigella flexneri] |
| `ipah` | primary | ShigaTyper:ipaH_c:1-640 ShigaTyper ipaH_c 1-640 [Shigella] |
| `ipah` | primary | ShigaTyper:ipaH_c:641-780 ShigaTyper ipaH_c 641-780 [Shigella] |
| `is1081` | primary | PZ498641.1 IS1081 family transposase fragment (300bp); MTBC 96/100 at 95%, non-TB Mycobacterium 2/43 (MTBC members) |
| `is6110` | primary | cpin-build insertion sequence IS6110 [GCF_000195955.2] |
| `isph-cdf` | primary | NZ_CP076401.1:1943117-1943956 4-hydroxy-3-methylbut-2-enyl diphosphate reductase IspH, second chromosomal marker [Clostridioides difficile CD6] |
| `khe` | primary | PZ143400.1 hemolysin khe [Klebsiella pneumoniae] |
| `lipl32` | primary | PZ599989.1 lipoprotein lipL32 [Leptospira interrogans] |
| `lyta3` | primary | NC_003028.3:1840882-1840405 autolysin lytA 3' half (fragmentation-resistant split) [Streptococcus pneumoniae TIGR4] |
| `lyta5` | primary | NC_003028.3:1841361-1840883 autolysin lytA 5' half (fragmentation-resistant split) [Streptococcus pneumoniae TIGR4] |
| `mapa` | primary | GCF_000009085.1 mapa [Campylobacter jejuni] |
| `mena-cd` | primary | NZ_LN831026.1:333379-334341 o-succinylbenzoate synthase MenC, second chromosomal marker [Corynebacterium diphtheriae NCTC 11397] |
| `mip` | primary | PX526202.1 macrophage infectivity potentiator mip [Legionella pneumophila] |
| `muri-cdf` | primary | NZ_CP076401.1:3962663-3963469 glutamate racemase MurI, chromosomal species anchor [Clostridioides difficile CD6] |
| `nuc` | primary | V01281.1 thermonuclease nuc [Staphylococcus aureus] |
| `ompa-cp` | primary | Z31593.1 major outer membrane protein [Chlamydia pneumoniae] |
| `ompa-cpn2` | primary | cpin-build major outer membrane protein [C. pneumoniae J138] |
| `ompa-cps` | primary | PZ860298.1 major outer membrane protein ompA [Chlamydia psittaci] |
| `ompw` | primary | X51948.1 outer membrane protein W [Vibrio cholerae] |
| `oxa51` | primary | MZ351777.1 beta-lactamase blaOXA-51 [Acinetobacter baumannii] |
| `p1a` | primary | U00089.2:180858-185741[p1a] P1 adhesin quarter 1/4 (fragmentation-resistant split) [Mycoplasmoides pneumoniae] |
| `p1c` | primary | U00089.2:180858-185741[p1c] P1 adhesin quarter 3/4 (fragmentation-resistant split) [Mycoplasmoides pneumoniae] |
| `paga` | primary | NC_007322.2:143779-146073 protective antigen pagA on pXO1 [Bacillus anthracis Ames Ancestor] |
| `pora` | primary | M21289.1 porin protein A porA [Neisseria gonorrhoeae] |
| `porb1b` | primary | NZ_KI391931.1:186504-187487 trimeric porin PorB.IB porB1b allele family [Neisseria gonorrhoeae FA19] |
| `rela-cd` | primary | NZ_LN831026.1:1595158-1596177 GTP pyrophosphokinase RelA/SpoT, chromosomal species anchor [Corynebacterium diphtheriae NCTC 11397] |
| `rfbe` | primary | NC_004337.2:2113945-2115201 polysaccharide biosynthesis protein rfbE [Shigella flexneri] |
| `rfbi` | primary | NC_004337.2:2110581-2110955 glycosyl translocase rfbI [Shigella flexneri] |
| `rfc` | primary | NC_004337.2:2110959-2112107 O-antigen polymerase rfc [Shigella flexneri] |
| `rfpb` | primary | CP000640.1:2979-4112 glycosyltransferase rfpB [Shigella dysenteriae] |
| `ribf-hpi` | primary | NZ_CP065991.1:1099665-1100312 GTP cyclohydrolase II RibF, chromosomal species anchor [Parahaemophilus parainfluenzae FDAARGOS_1000] |
| `rpob-cs` | primary | MW380341.1 RNA polymerase beta rpoB [Cronobacter sakazakii] |
| `sb11_wzx` | primary | ShigaTyper ShigellaRef5 Sb11_wzx [Shigella boydii] |
| `sb11_wzy` | primary | ShigaTyper ShigellaRef5 Sb11_wzy [Shigella boydii] |
| `sb12_wzx` | primary | ShigaTyper ShigellaRef5 Sb12_wzx [Shigella boydii] |
| `sb12_wzy` | primary | ShigaTyper ShigellaRef5 Sb12_wzy [Shigella boydii] |
| `sb13_wzx` | primary | ShigaTyper:ShigellaRef5 Sb13_wzx [Shigella] |
| `sb14_wzx` | primary | ShigaTyper ShigellaRef5 Sb14_wzx [Shigella boydii] |
| `sb14_wzy` | primary | ShigaTyper ShigellaRef5 Sb14_wzy [Shigella boydii] |
| `sb15_wzx` | primary | ShigaTyper ShigellaRef5 Sb15_wzx [Shigella boydii] |
| `sb15_wzy` | primary | ShigaTyper ShigellaRef5 Sb15_wzy [Shigella boydii] |
| `sb16_wzx` | primary | ShigaTyper:ShigellaRef5 Sb16_wzx [Shigella] |
| `sb16_wzy` | primary | ShigaTyper ShigellaRef5 Sb16_wzy [Shigella boydii] |
| `sb17_wzx` | primary | ShigaTyper ShigellaRef5 Sb17_wzx [Shigella boydii] |
| `sb17_wzy` | primary | ShigaTyper ShigellaRef5 Sb17_wzy [Shigella boydii] |
| `sb18_wzx` | primary | ShigaTyper ShigellaRef5 Sb18_wzx [Shigella boydii] |
| `sb18_wzy` | primary | ShigaTyper ShigellaRef5 Sb18_wzy [Shigella boydii] |
| `sb19_wzx` | primary | ShigaTyper ShigellaRef5 Sb19_wzx [Shigella boydii] |
| `sb19_wzy` | primary | ShigaTyper ShigellaRef5 Sb19_wzy [Shigella boydii] |
| `sb1_wzx` | primary | ShigaTyper ShigellaRef5 Sb1_wzx [Shigella boydii] |
| `sb1_wzy` | primary | ShigaTyper ShigellaRef5 Sb1_wzy [Shigella boydii] |
| `sb2_wzx` | primary | ShigaTyper ShigellaRef5 Sb2_wzx [Shigella boydii] |
| `sb2_wzy` | primary | ShigaTyper ShigellaRef5 Sb2_wzy [Shigella boydii] |
| `sb3_wzx` | primary | ShigaTyper ShigellaRef5 Sb3_wzx [Shigella boydii] |
| `sb3_wzy` | primary | ShigaTyper ShigellaRef5 Sb3_wzy [Shigella boydii] |
| `sb4_wzx` | primary | ShigaTyper ShigellaRef5 Sb4_wzx [Shigella boydii] |
| `sb4_wzy` | primary | ShigaTyper ShigellaRef5 Sb4_wzy [Shigella boydii] |
| `sb5_wzx` | primary | ShigaTyper ShigellaRef5 Sb5_wzx [Shigella boydii] |
| `sb5_wzy` | primary | ShigaTyper ShigellaRef5 Sb5_wzy [Shigella boydii] |
| `sb6_wzx` | primary | ShigaTyper ShigellaRef5 Sb6_wzx [Shigella boydii] |
| `sb6_wzy` | primary | ShigaTyper ShigellaRef5 Sb6_wzy [Shigella boydii] |
| `sb7_wzx` | primary | ShigaTyper ShigellaRef5 Sb7_wzx [Shigella boydii] |
| `sb7_wzy` | primary | ShigaTyper ShigellaRef5 Sb7_wzy [Shigella boydii] |
| `sb8_wzx` | primary | ShigaTyper ShigellaRef5 Sb8_wzx [Shigella boydii] |
| `sb8_wzy` | primary | ShigaTyper ShigellaRef5 Sb8_wzy [Shigella boydii] |
| `sb9_wzx` | primary | ShigaTyper ShigellaRef5 Sb9_wzx [Shigella boydii] |
| `sb9_wzy` | primary | ShigaTyper ShigellaRef5 Sb9_wzy [Shigella boydii] |
| `sbprov_wzx` | primary | ShigaTyper ShigellaRef5 SbProv_wzx [Shigella boydii] |
| `sbprov_wzy` | primary | ShigaTyper ShigellaRef5 SbProv_wzy [Shigella boydii] |
| `sd10_wzx` | primary | ShigaTyper ShigellaRef5 Sd10_wzx [Shigella dysenteriae] |
| `sd10_wzy` | primary | ShigaTyper ShigellaRef5 Sd10_wzy [Shigella dysenteriae] |
| `sd11_wzx` | primary | ShigaTyper:ShigellaRef5 Sd11_wzx [Shigella] |
| `sd12_wzx` | primary | ShigaTyper ShigellaRef5 Sd12_wzx [Shigella dysenteriae] |
| `sd12_wzy` | primary | ShigaTyper ShigellaRef5 Sd12_wzy [Shigella dysenteriae] |
| `sd13_wzx` | primary | ShigaTyper ShigellaRef5 Sd13_wzx [Shigella dysenteriae] |
| `sd13_wzy` | primary | ShigaTyper ShigellaRef5 Sd13_wzy [Shigella dysenteriae] |
| `sd14_wzx` | primary | ShigaTyper ShigellaRef5 Sd14_wzx [Shigella dysenteriae] |
| `sd14_wzy` | primary | ShigaTyper ShigellaRef5 Sd14_wzy [Shigella dysenteriae] |
| `sd15_wzx` | primary | ShigaTyper ShigellaRef5 Sd15_wzx [Shigella dysenteriae] |
| `sd15_wzy` | primary | ShigaTyper ShigellaRef5 Sd15_wzy [Shigella dysenteriae] |
| `sd1_rfp` | primary | ShigaTyper ShigellaRef5 Sd1_rfp [Shigella dysenteriae] |
| `sd1_wzx` | primary | ShigaTyper ShigellaRef5 Sd1_wzx [Shigella dysenteriae] |
| `sd1_wzy` | primary | ShigaTyper ShigellaRef5 Sd1_wzy [Shigella dysenteriae] |
| `sd2_wzx` | primary | ShigaTyper ShigellaRef5 Sd2_wzx [Shigella dysenteriae] |
| `sd2_wzy` | primary | ShigaTyper ShigellaRef5 Sd2_wzy [Shigella dysenteriae] |
| `sd3_wzx` | primary | ShigaTyper ShigellaRef5 Sd3_wzx [Shigella dysenteriae] |
| `sd3_wzy` | primary | ShigaTyper ShigellaRef5 Sd3_wzy [Shigella dysenteriae] |
| `sd4_wzx` | primary | ShigaTyper ShigellaRef5 Sd4_wzx [Shigella dysenteriae] |
| `sd4_wzy` | primary | ShigaTyper ShigellaRef5 Sd4_wzy [Shigella dysenteriae] |
| `sd5_wzx` | primary | ShigaTyper:ShigellaRef5 Sd5_wzx [Shigella] |
| `sd6_wzx` | primary | ShigaTyper ShigellaRef5 Sd6_wzx [Shigella dysenteriae] |
| `sd6_wzy` | primary | ShigaTyper ShigellaRef5 Sd6_wzy [Shigella dysenteriae] |
| `sd7_wzx` | primary | ShigaTyper:ShigellaRef5 Sd7_wzx [Shigella] |
| `sd8_wzx` | primary | ShigaTyper ShigellaRef5 Sd8_wzx [Shigella dysenteriae] |
| `sd8_wzy` | primary | ShigaTyper ShigellaRef5 Sd8_wzy [Shigella dysenteriae] |
| `sd9_wzx` | primary | ShigaTyper ShigellaRef5 Sd9_wzx [Shigella dysenteriae] |
| `sd9_wzy` | primary | ShigaTyper ShigellaRef5 Sd9_wzy [Shigella dysenteriae] |
| `sdprov_wzx` | primary | ShigaTyper ShigellaRef5 SdProv_wzx [Shigella dysenteriae] |
| `sdprov_wzy` | primary | ShigaTyper ShigellaRef5 SdProv_wzy [Shigella dysenteriae] |
| `sdprove_wzx` | primary | ShigaTyper ShigellaRef5 SdProvE_wzx [Shigella dysenteriae] |
| `sdprove_wzy` | primary | ShigaTyper ShigellaRef5 SdProvE_wzy [Shigella dysenteriae] |
| `sera-hpi` | primary | NZ_CP065991.1:1996188-1997420 phosphoglycerate dehydrogenase SerA, second chromosomal marker [Parahaemophilus parainfluenzae FDAARGOS_1000] |
| `sf6_wzx` | primary | ShigaTyper:ShigellaRef5 Sf6_wzx [Shigella] |
| `sonnei_psuk` | primary | GCF_002950395.1:595851-596792 pseudouridine kinase [Shigella sonnei] |
| `speb` | primary | GCF_000006785.1 speb [Streptococcus pyogenes] |
| `spi-yp` | primary | NC_003143.1:1900484-1901470 sugar phosphate isomerase/epimerase, chromosomal species anchor [Yersinia pestis CO92] |
| `ss_methylase` | primary | ShigaTyper:ShigellaRef5 Ss_methylase [Shigella] |
| `ssav` | primary | NC_003197.2:1493647-1495692 SPI-2 type III secretion system apparatus protein SsaV [Salmonella enterica Typhimurium LT2] |
| `ssec` | primary | NC_003197.2:1484988-1486442 SPI-2 type III secretion system translocon protein SseC [Salmonella enterica Typhimurium LT2] |
| `tcda` | primary | M30307.1 toxin A tcdA [Clostridioides difficile] |
| `tox` | primary | KX703000.1 diphtheria toxin tox [Corynebacterium diphtheriae] |
| `toxrf` | primary | OR123876.1 transmembrane regulatory protein toxR [Vibrio fluvialis] |
| `tpp47` | primary | AE000520.1:622266-623570 47 kDa membrane lipoprotein tpp47 [Treponema pallidum] |
| `tuf-mp` | primary | NZ_LR214945.1:25477-26661 elongation factor Tu, chromosomal species anchor [Mycoplasmoides pneumoniae NCTC10119] |
| `uida` | primary | NC_000913.3:1694260-1696071 beta-D-glucuronidase uidA [Escherichia coli] |
| `urea` | primary | M60398.1 urease subunit alpha [Helicobacter pylori] |
| `vvha` | primary | PQ308339.1 hemolysin vvhA [Vibrio vulnificus] |
| `wbgz` | primary | CP000039.1:204752-206671 putative epimerase/dehydratase wbgZ [Shigella sonnei] |
| `zadh` | primary | NC_015761.1:1659167-1660180 zinc-dependent alcohol dehydrogenase [Salmonella bongori NCTC 12419] |
| `adk` | confirm | CP009981.1:4359650-4360300 adenylate kinase adk, Bacillus cereus group common marker [Bacillus anthracis Ames BA1004] |
| `capb` | confirm | NC_007323.3:55599-56993 capsule biosynthesis capB on pXO2 [Bacillus anthracis Ames Ancestor] |
| `cards` | confirm | AF390408.1 CARDS toxin [Mycoplasmoides pneumoniae] |
| `cdsa-citrobacter` | confirm | GCF_033726075.1:U4W25_RS05535 Citrobacter cdsA phosphatidate cytidylyltransferase (858bp); covers C. amalonaticus/farmeri at 95-100%, Enterobacteriaceae max 68-86% |
| `dota` | confirm | MW092166.1 dotA [Legionella pneumophila] |
| `fema` | confirm | X17688.1 methicillin resistance femA [Staphylococcus aureus] |
| `gyrb-kpn` | confirm | PZ127011.1 DNA gyrase subunit B gyrB [Klebsiella pneumoniae] |
| `gyrb-pae` | confirm | PZ521782.1 DNA gyrase subunit B gyrB [Pseudomonas aeruginosa] |
| `inlj` | confirm | AL592102.1 internalin J inlJ [Listeria monocytogenes] |
| `irob` | confirm | PV799927.1 glycosyltransferase iroB [Salmonella enterica] |
| `lacy` | confirm | NC_000913.3:361918-362218 lactose permease lacY 5' region [Escherichia coli] |
| `leus-citrobacter` | confirm | GCF_011064845.1:G4551_RS07165 Citrobacter leuS leucine--tRNA ligase (2583bp); E. coli/Salmonella/Klebsiella/Cronobacter max 85-89% at 400 genomes |
| `pla` | confirm | PX130171.1 plasminogen activator pla pPCP1 [Yersinia pestis] |
| `prs` | confirm | LC700425.1 phosphoribosyl pyrophosphate synthetase prs [Listeria monocytogenes] |
| `psaa` | confirm | AF030366.1 manganese transport psaA [Streptococcus pneumoniae] |
| `ptxs1` | confirm | NZ_CP025371.1:84308-85117 pertussis toxin S1 subunit ptxA [Bordetella pertussis] |
| `rpob-aba` | confirm | QB079536.1 RNA polymerase beta rpoB [Acinetobacter baumannii] |
| `rpod` | confirm | M14427.1 rpoD operon region (dnaG-rpoD) [Salmonella enterica] |
| `sodc` | confirm | PP471286.1 superoxide dismutase sodC [Neisseria meningitidis] |
| `tcdb` | confirm | PQ863731.1 toxin B tcdB [Clostridioides difficile] |
| `tcfa3` | confirm | NZ_CP025371.1:1277887-1276858R tracheal colonization factor tcfA 3' half (fragmentation-resistant split) [Bordetella pertussis] |
| `tcfa5` | confirm | NZ_CP025371.1:1274915-1277886 tracheal colonization factor tcfA 5' half (fragmentation-resistant split) [Bordetella pertussis] |
| `tlh` | confirm | M36437.1 thermolabile hemolysin tlh [Vibrio parahaemolyticus] |
| `urec` | confirm | M60398.1 urease subunit gamma/ureC [Helicobacter pylori] |
| `yada` | confirm | NC_008791.1:47054-48322 Yersinia adhesin yadA on pYV plasmid, virulence reporting [Yersinia enterocolitica 8081] |
| `yddg-ye` | confirm | NC_008800.1:823440-824327 aromatic amino acid transporter YddG, second chromosomal marker [Yersinia enterocolitica 8081] |
| `bontb` | typing | M81186.1 botulinum neurotoxin type B [Clostridium botulinum] |
| `bonte` | typing | X62089.1 botulinum neurotoxin type E [Clostridium botulinum] |
| `safc` | typing | NC_003197.2:343560-346076 saf atypical fimbrial operon [Salmonella enterica] |
| `bima-bp` | virulence | NZ_AP028078.1:2020709-2022298 BimA(Bp) actin-nucleating factor (virulence reporter); present in 95/100 clinical genomes at 95%+ identity |
| `sctn-bp` | virulence | NZ_AP028078.1:1898238-1899587 T3SS ATPase SctN (virulence reporter); present in 99/100 clinical genomes at 95%+ identity |
| `lpxa` | control | AL111168.1:251030-251821 lpxA [Campylobacter jejuni] |
| `lpxa` | control | lpxA_2 lpxA [Campylobacter coli] |
| `rpob-bacillus_anthracis` | control | NC_007530.2:108391-111924 RNA polymerase beta subunit rpoB, single-copy chromosome control [Bacillus anthracis Ames Ancestor] |
| `rpob-bordetella_pertussis` | control | NC_002929.2:12806-13978 rpoB [Bordetella pertussis] |
| `rpob-chlamydia_pneumoniae` | control | cpin-build rpoB window [GCF_000008745.1; CPN_RS00410] |
| `rpob-clostridioides_difficile` | control | NC_009089.1:91896-92362 rpoB [Clostridioides difficile] |
| `rpob-clostridium_perfringens` | control | NZ_CP065681.1:591382-592221 rpoB [Clostridium perfringens] |
| `rpob-corynebacterium_diphtheriae` | control | NC_002935.2:410798-411818 rpoB [Corynebacterium diphtheriae] |
| `rpob-enterococcus_faecalis` | control | NZ_KB944666.1:168618-169154 rpoB [Enterococcus faecalis] |
| `rpob-escherichia_coli` | control | NC_002695.2:4991564-4992488 rpoB [Escherichia coli] |
| `rpob-haemophilus_influenzae` | control | NC_000907.1:536660-537984 rpoB [Haemophilus influenzae] |
| `rpob-legionella_pneumophila` | control | NC_002942.5:371299-372178 rpoB [Legionella pneumophila] |
| `rpob-mycobacterium_tuberculosis` | control | cpin-build rpoB window [GCF_000195955.2; Rv0667] |
| `rpob-neisseria_gonorrhoeae` | control | NC_002946.2:1821201-1822430 rpoB [Neisseria gonorrhoeae] |
| `rpob-shigella` | control | NC_004337.2:4202294-4203218 rpoB [Shigella] |
| `rpob-streptococcus_agalactiae` | control | NC_004116.1:180465-181082 rpoB [Streptococcus agalactiae] |
| `rpob-streptococcus_pyogenes` | control | NC_002737.1:94763-95380 rpoB [Streptococcus pyogenes] |
| `rpob-vibrio_parahaemolyticus` | control | NC_004603.1:3114701-3115624 rpoB [Vibrio parahaemolyticus] |

### cpin database (62 sequences)

| Gene | Role | Accession / reference |
|---|---|---|
| `bp26` | primary | GCF_000742195.1:DK47_RS01655 |
| `omp25` | primary | GCF_000742195.1:DK47_RS05110 |
| `flab` | primary | GCF_000008685.2:BB_RS00725 |
| `ospa` | primary | GCF_000008685.2:BB_RS05180 |
| `inv-yptb` | primary | GCF_000834295.1:BZ17_RS04710 |
| `virf` | primary | GCF_000834295.1:BZ17_RS00485 |
| `rpob-cf` | primary | GCF_011064845.1:G4551_RS22445 |
| `groel-anaplasma` | primary | GCF_000013125.1:APH_RS01055 |
| `rpob-eal` | primary | GCF_988247085.1:ADA2X2_RS04935 |
| `gyrb-eal` | primary | GCF_988247085.1:ADA2X2_RS06375 |
| `huga` | primary | GCF_057076405.1:ACLFAZ_RS09910 |
| `rpob-vf` | primary | GCF_002796765.2:CV024_RS15015 |
| `gyrb-vf` | primary | CV024_RS01000 DNA topoisomerase (ATP-hydrolyzing) subunit B [GCF_002796765.2] |
| `tul4` | primary | GCF_000833335.1:AW21_RS05940 |
| `fopa` | primary | GCF_000833335.1:AW21_RS00545 |
| `bima-bm` | primary | GCF_000011705.1:BMA_RS19640 |
| `rpob-bg` | primary | GCF_000194745.1:BGLA_RS01430 |
| `gyrb-bg` | primary | GCF_000194745.1:BGLA_RS00015 |
| `hsp65` | primary | GCF_000009805.1:NFA_RS26175 |
| `gyrb-no` | primary | GCF_000009805.1:NFA_RS00030 |
| `glta-bartonella` | primary | GCF_058804955.1:AC3B40_RS02630 |
| `rpob-bh` | primary | GCF_058804955.1:AC3B40_RS02490 |
| `glta-rickettsia` | primary | GCF_044059125.1:Q3C06_RS02045 |
| `ompb` | primary | GCF_044059125.1:Q3C06_RS00930 |
| `ompa-cps2` | primary | major outer membrane protein [C. psittaci 01DC12] |
| `its-cryptococcus` | primary | ITS1 [QB149920.1] |
| `its-aspergillus` | primary | ITS1 [QB226617.1] |
| `its-pneumocystis` | primary | ITS1 [OR475700.1] |
| `its-coccidioides` | primary | ITS1 [MH855473.1] |
| `its-histoplasma` | primary | ITS1 [PZ136800.1] |
| `its-blastomyces` | primary | ITS1 [MH859201.1] |
| `its-paracoccidioides` | primary | ITS1 [MH860706.1] |
| `its-talaromyces` | primary | ITS1 [MH862158.1] |
| `its-rhinocladiella` | primary | ITS1 [QB145340.1] |
| `its-cladophialophora` | primary | ITS1 [PZ950024.1] |
| `its-fusarium` | primary | ITS1 [QB240736.1] |
| `its-sporothrix` | primary | ITS1 [MH859027.1] |
| `its-candida` | primary | ITS1-5.8S-ITS2 [GCF_000182965.3] |
| `ompa-cps` | primary | major outer membrane protein ompA [Chlamydia psittaci] |
| `rpob-plesiomonas_shigelloides` | control | rpoB window [GCF_057076405.1; NZ_CP178175.1] |
| `rpob-yersinia_pseudotuberculosis` | control | rpoB window [GCF_000834295.1; NZ_CP009712.1] |
| `rpob-brucella` | control | rpoB window [GCF_000742195.1; DK47_RS02685] |
| `rpob-borrelia_burgdorferi` | control | rpoB window [GCF_000008685.2; BB_RS01915] |
| `rpob-burkholderia_mallei` | control | rpoB window [GCF_000011705.1; BMA_RS12510] |
| `rpob-chlamydia_psittaci` | control | rpoB window [GCF_000191925.1; CPSIT_RS03430] |
| `rpob-bartonella` | control | rpoB window [GCF_058804955.1; AC3B40_RS02490] |
| `rpob-rickettsiaceae` | control | rpoB window [GCF_044059125.1; Q3C06_RS03395] |
| `rpob-anaplasmataceae` | control | rpoB window [GCF_000013125.1; APH_RS04060] |
| `rpob-francisella_tularensis` | control | rpoB window [GCF_000833335.1; AW21_RS02655] |
| `16s-rickettsiaceae` | primary | PV716478.1 — Rickettsia rickettsii 16S rRNA family barcode (1427bp; PV716478.1) |
| `16s-anaplasmataceae` | primary | AF147752.2 — Ehrlichia chaffeensis 16S rRNA family barcode (1435bp; AF147752.2) |
| `bena-aspergillus` | confirm | PZ611996.1 — Aspergillus benA beta-tubulin barcode (506bp; Penicillium/Talaromyces 0/199 at 85%) |
| `tef1-fusarium` | confirm | QB150418.1 — Fusarium TEF1 translation elongation factor 1-alpha barcode (683bp; Trichoderma 0/87 at 85%) |
| `mtlsu-pneumocystis` | confirm | PZ378845.1 — Pneumocystis jirovecii mtLSU rRNA barcode (255bp) |
| `ahh1` | confirm | PZ301496.1 — hemolysin ahh1 [Aeromonas hydrophila] |
| `gyrb-ahyd` | primary | GCF_000586055.1:ASM58605v1 — Aeromonas hydrophila gyrB (2412bp); 100/100 panel at 97%, nearest A. dhakensis max 95.7% |
| `gyrb-acav` | primary | GCF_056863505.1:ASM5686350v1 — Aeromonas caviae gyrB (2412bp); 100/100 panel at 96%, other Aeromonas max 94.7% |
| `rpob-aver` | primary | GCF_026016025.1:ASM2601602v1 — Aeromonas veronii rpoB (4305bp); 48/99 panel at 98%, other Aeromonas max 95.6% (jandaei 97.3%) |
| `gyrb-adha` | primary | GCF_057395915.1:ASM5739591v1 — Aeromonas dhakensis gyrB (2412bp); 95/100 panel at 97%, A. hydrophila max 95.8% |
| `gyrb-ajan` | primary | GCF_016127195.1:ASM1612719v1 — Aeromonas jandaei gyrB (2412bp); 48/96 panel at 98%, A. veronii max 95.9% |
| `gyrb-asch` | primary | GCF_001447335.1:ASM144733v1 — Aeromonas schubertii gyrB (2412bp); 16/16 panel at 90%, other Aeromonas max 88.9% |
| `gyrb-asal` | primary | GCF_028358575.1:ASM2835857v1 — Aeromonas salmonicida gyrB (2415bp); 95/95 panel at 93%, other Aeromonas max 92.7% |

## Detectable pathogens and marker genes

### default database (48 rules)

| Species | Rule genes | min hits | min identity | Constraints |
|---|---|---|---|---|
| *Salmonella bongori* | `inva`, `asst`, `zadh` | 2 | 90% | require `inva`; priority over *Salmonella*, *Salmonella enterica* |
| *Salmonella enterica* | `inva`, `ssav`, `ssec` | 2 | 90% | require `inva`; exclude `asst`, `zadh`; priority over *Salmonella* |
| *Salmonella* | `inva` | 1 | 90% | — |
| *Vibrio parahaemolyticus* | `tlh` | 1 | 90% | — |
| *Parahaemophilus parainfluenzae* | `ribf-hpi`, `sera-hpi` | 1 | 90% | require `ribf-hpi` |
| *Listeria monocytogenes* | `hly` | 1 | 90% | — |
| *Vibrio cholerae* | `ompw` | 1 | 85% | — |
| *Vibrio vulnificus* | `vvha` | 1 | 90% | — |
| *Staphylococcus aureus* | `nuc` | 1 | 90% | — |
| *Klebsiella pneumoniae* | `khe` | 1 | 90% | — |
| *Acinetobacter baumannii* | `oxa51` | 1 | 90% | — |
| *Pseudomonas aeruginosa* | `ecfx` | 1 | 90% | — |
| *Enterococcus faecalis* | `ddl-ef` | 1 | 90% | — |
| *Enterococcus faecium* | `ddl-efm` | 1 | 90% | — |
| *Streptococcus pneumoniae* | `lyta5`, `lyta3` | 1 | 90% | — |
| *Streptococcus pyogenes* | `speb` | 1 | 90% | — |
| *Streptococcus agalactiae* | `cfb` | 1 | 90% | — |
| *Neisseria meningitidis* | `sodc`, `ctra` | 1 | 90% | require `sodc` |
| *Neisseria gonorrhoeae* | `pora`, `porb1b` | 1 | 90% | — |
| *Clostridioides difficile* | `muri-cdf`, `isph-cdf`, `tcda`, `tcdb` | 1 | 90% | require `muri-cdf` |
| *Cronobacter sakazakii* | `rpob-cs` | 1 | 95% | exclude `speb` |
| *Legionella pneumophila* | `mip` | 1 | 90% | — |
| *Mycoplasmoides pneumoniae* | `tuf-mp`, `gyrb-mp`, `p1a`, `p1c` | 1 | 90% | require `tuf-mp` |
| *Helicobacter pylori* | `urea`, `urec` | 1 | 90% | — |
| *Bordetella pertussis* | `cupin-bp`, `ptxs1`, `tcfa5`, `tcfa3` | 2 | 90% | require `cupin-bp` |
| *Corynebacterium diphtheriae* | `rela-cd`, `mena-cd`, `tox` | 1 | 90% | require `rela-cd` |
| *Haemophilus influenzae* | `hpd` | 1 | 90% | — |
| *Streptococcus suis* | `gdh` | 1 | 90% | — |
| *Burkholderia pseudomallei* | `glgb-bp`, `bima-bp`, `sctn-bp` | 1 | 95% | require `glgb-bp` |
| *Leptospira* | `lipl32` | 1 | 90% | — |
| *Treponema pallidum* | `tpp47` | 1 | 90% | — |
| *Bacillus anthracis* | `adk`, `ba5345`, `paga`, `capb` | 2 | 90% | require `adk`, `ba5345`; priority over *Bacillus cereus group* |
| *Bacillus cereus group* | `adk` | 1 | 90% | — |
| *Yersinia pestis* | `spi-yp`, `btub-yp`, `caf1`, `pla` | 1 | 90% | require `spi-yp` |
| *Yersinia enterocolitica* | `glk-ye`, `yddg-ye`, `ail`, `yada` | 1 | 90% | require `glk-ye` |
| *Clostridium botulinum* | `bonta`, `bontb`, `bonte`, `bontc`, `bontd`, `bontf` | 1 | 80% | — |
| *Clostridium perfringens* | `cpa` | 1 | 90% | — |
| *Escherichia coli* | `uida`, `lacy` | 2 | 95% | — |
| *Shigella flexneri* | `ipah`, `rfc`, `rfbe`, `rfbi`, `sf6_wzx` | 2 | 80% | require `ipah`; coverage 50%; priority over *Shigella*, *Escherichia coli* |
| *Shigella sonnei* | `ipah`, `ss_methylase`, `cada`, `wbgz`, `sonnei_psuk` | 3 | 85% | require `ipah`; coverage 50%; priority over *Shigella*, *Escherichia coli* |
| *Shigella dysenteriae* | `ipah`, `sd1-4/6/8-10/12-15` + provisional `wzx`/`wzy`, `sd5_wzx`, `sd7_wzx`, `sd11_wzx`, `sd1_rfp`, `rfpb` | 2 | 80% | require `ipah`; coverage 50%; priority over *Shigella*, *Escherichia coli* |
| *Shigella boydii* | `ipah`, `sb1-12/14-19` + provisional `wzx`/`wzy`, `sb13_wzx`, `sb16_wzx`, `heparinase` | 2 | 80% | require `ipah`; coverage 50%; priority over *Shigella*, *Escherichia coli* |
| *Shigella* | `ipah` | 1 | 80% | require `ipah`; exclude `lacy`; coverage 50%; priority over *Escherichia coli* |
| *Campylobacter jejuni* | `mapa`, `hipo`, `cadf` | 2 | 90% | — |
| *Campylobacter coli* | `ceue` | 1 | 85% | exclude `hipo`, `cadf` |
| *Mycobacterium tuberculosis* | `is6110`, `is1081` | 1 | 96% | — |
| *Citrobacter* | `gyrb-cf`, `leus-citrobacter`, `cdsa-citrobacter` | 1 | 91% | — |
| *Chlamydia pneumoniae* | `ompa-cp`, `ompa-cpn2` | 1 | 94% | — |

Rules without an explicit coverage value use the global 60% floor. Rule-level
overrides in `default` are 50% for the four Shigella species, the `Shigella`
genus, and *Campylobacter jejuni*/*C. coli*, and 55% for *Chlamydia pneumoniae*.

### cpin database (34 rules)

| Pathogen / group | Rule genes | Min hits | Min identity | Min coverage | Constraints |
|---|---|---|---|---|---|
| *Brucella* | `bp26`, `omp25` | 2 | 93% | — | — |
| *Borreliella burgdorferi* | `flab`, `ospa` | 2 | 93% | — | — |
| *Yersinia pseudotuberculosis* | `inv-yptb`, `virf` | 2 | 94% | — | exclude `pla` |
| *Bartonella* | `glta-bartonella`, `rpob-bh` | 2 | 85% | — | — |
| *Rickettsiaceae* | `glta-rickettsia`, `ompb`, `16s-rickettsiaceae` | 1 | 90% | 55% | — |
| *Anaplasmataceae* | `groel-anaplasma`, `16s-anaplasmataceae` | 1 | 85% | — | — |
| *Chlamydia psittaci* | `ompa-cps`, `ompa-cps2` | 1 | 94% | 55% | — |
| *Escherichia albertii* | `gyrb-eal` | 1 | 92% | — | — |
| *Plesiomonas shigelloides* | `huga` | 1 | 92% | — | — |
| *Vibrio fluvialis* | `rpob-vf`, `gyrb-vf` | 2 | 92% | — | — |
| *Francisella tularensis* | `tul4`, `fopa` | 2 | 93% | — | — |
| *Burkholderia mallei* | `bima-bm` | 1 | 98% | — | priority over *Burkholderia pseudomallei* |
| *Burkholderia gladioli* | `rpob-bg`, `gyrb-bg` | 2 | 92% | — | — |
| *Nocardia* | `hsp65`, `gyrb-no` | 1 | 91% | 55% | — |
| *Cryptococcus* | `its-cryptococcus` | 1 | 88% | 50% | — |
| *Aspergillus* | `its-aspergillus`, `bena-aspergillus` | 1 | 92% | 50% | — |
| *Pneumocystis* | `its-pneumocystis`, `mtlsu-pneumocystis` | 1 | 92% | 50% | — |
| *Coccidioides* | `its-coccidioides` | 1 | 92% | 50% | — |
| *Histoplasma* | `its-histoplasma` | 1 | 92% | 50% | — |
| *Blastomyces* | `its-blastomyces` | 1 | 92% | 50% | — |
| *Paracoccidioides* | `its-paracoccidioides` | 1 | 92% | 50% | — |
| *Talaromyces marneffei* | `its-talaromyces` | 1 | 92% | 50% | — |
| *Rhinocladiella* | `its-rhinocladiella` | 1 | 92% | 50% | — |
| *Cladophialophora* | `its-cladophialophora` | 1 | 92% | 50% | — |
| *Fusarium* | `its-fusarium`, `tef1-fusarium` | 1 | 92% | 50% | — |
| *Sporothrix* | `its-sporothrix` | 1 | 92% | 50% | — |
| *Candida* | `its-candida` | 1 | 85% | 50% | — |
| *Aeromonas hydrophila* | `gyrb-ahyd`, `ahh1` | 1 | 97% | — | require `gyrb-ahyd` |
| *Aeromonas caviae* | `gyrb-acav` | 1 | 96% | — | — |
| *Aeromonas veronii* | `rpob-aver` | 1 | 98% | — | — |
| *Aeromonas dhakensis* | `gyrb-adha` | 1 | 97% | — | — |
| *Aeromonas jandaei* | `gyrb-ajan` | 1 | 97% | — | — |
| *Aeromonas schubertii* | `gyrb-asch` | 1 | 90% | — | — |
| *Aeromonas salmonicida* | `gyrb-asal` | 1 | 93% | — | — |

## Customizing

Edit the runtime copy at `~/.local/share/gside/db/D1_marker/default/marker_rules.yaml`
or `~/.local/share/gside/db/D1_marker/cpin/marker_rules.yaml` (repository
source paths are under `data/db/D1_marker/`; fields documented in
[Marker Rules](../reference/marker-rules.md)). No index rebuild is needed:
gseek fingerprints `markers.fasta` and refreshes its cached index when the
file changes.
