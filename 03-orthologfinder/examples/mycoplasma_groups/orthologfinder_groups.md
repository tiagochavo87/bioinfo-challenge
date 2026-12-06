# OrthologFinder groups: 4 proteomes

Connected components of the pairwise RBH graph · E ≤ 1e-05 · coverage ≥ 50% · precomputed tabular hits

| proteomes | ortholog groups (≥2 proteins) | groups in all 4 | single-copy core | proteins without RBH |
|---|---|---|---|---|
| **4** | **519** | **261** | **254** | **1,065** |

## Pairwise RBH

| a | b | rbh_pairs | median_identity |
|---|---|---|---|
| M_agalactiae | M_gallisepticum | 329 | 38.18 |
| M_agalactiae | M_genitalium | 282 | 37.55 |
| M_agalactiae | M_hyopneumoniae | 372 | 44.55 |
| M_gallisepticum | M_genitalium | 372 | 44.9 |
| M_gallisepticum | M_hyopneumoniae | 313 | 39.16 |
| M_genitalium | M_hyopneumoniae | 269 | 38.6 |

![pairwise_rbh](plots/pairwise_rbh.png)

![pairwise_identity](plots/pairwise_identity.png)

## Group occupancy

![occupancy](plots/occupancy.png)

A group is single-copy when it holds at most one protein per proteome. density = fraction of all possible RBH links inside the group that were found (1 = every member is the RBH of every other).

## Single-copy core (254 groups)

| group | size | n_proteomes | single_copy | density | M_agalactiae | M_gallisepticum | M_genitalium | M_hyopneumoniae | gene | product |
|---|---|---|---|---|---|---|---|---|---|---|
| OG00011 | 4 | 4 | True | 1 | CBH40238.1 | AAP56353.1 | AAC72490.1 | AAZ44095.2 |  | chromosomal replication initiator protein DnaA |
| OG00012 | 4 | 4 | True | 0.6667 | CBH40239.1 | AAP57076.2 | AAC71217.2 | AAZ44096.1 |  | DNA polymerase III, beta chain |
| OG00013 | 4 | 4 | True | 1 | CBH40251.1 | AAP56939.2 | AAC71337.1 | AAZ44691.2 |  | ABC transporter, ATP binding protein, P59 |
| OG00014 | 4 | 4 | True | 0.6667 | CBH40252.1 | AAP56938.1 | AAC71338.1 | AAZ44692.1 |  | Sugar ABC transporter Permease |
| OG00015 | 4 | 4 | True | 1 | CBH40253.1 | AAP56937.2 | AAC71339.1 | AAZ44693.2 |  | Sugar ABC transporter permease protein |
| OG00016 | 4 | 4 | True | 1 | CBH40275.1 | AAP57029.2 | AAC71473.1 | AAZ44724.2 |  | cysteinyl-tRNA synthetase |
| OG00017 | 4 | 4 | True | 1 | CBH40276.1 | AAP57028.1 | AAC71472.1 | AAZ44723.1 |  | tRNA/rRNA methyltransferase |
| OG00018 | 4 | 4 | True | 0.5 | CBH40280.1 | AAP56997.2 | AAC71270.1 | AAZ44720.1 |  | Transcription antitermination protein (NusG) |
| OG00019 | 4 | 4 | True | 1 | CBH40282.1 | AAP56439.2 | AAC72455.1 | AAZ44622.1 |  | uridylate kinase |
| OG00020 | 4 | 4 | True | 1 | CBH40283.1 | AAP56440.2 | AAC72456.1 | AAZ44621.2 |  | ribosome recycling factor |
| OG00021 | 4 | 4 | True | 1 | CBH40287.1 | AAP56360.2 | AAC72483.1 | AAZ44735.2 |  | dimethyladenosine transferase |
| OG00022 | 4 | 4 | True | 1 | CBH40288.1 | AAP57068.2 | AAC71225.1 | AAZ44736.2 |  | Conserved Hypothetical protein, Putative deoxyribonuclease (YabD) Deoxyribonuclease (TatD) |
| OG00023 | 4 | 4 | True | 1 | CBH40289.1 | AAP57069.2 | AAC71224.1 | AAZ44296.1 |  | TRNA modification GTPase (TrmE) |
| OG00024 | 4 | 4 | True | 1 | CBH40291.1 | AAP56661.1 | AAC71523.1 | AAZ44125.1 |  | Glyceraldehyde 3 phosphate dehydrogenase(GAPDH) |
| OG00025 | 4 | 4 | True | 1 | CBH40292.1 | AAP57072.2 | AAC71221.1 | AAZ44334.2 |  | seryl-tRNA synthetase |
| OG00026 | 4 | 4 | True | 1 | CBH40294.1 | AAP56357.1 | AAC72486.1 | AAZ44759.1 |  | 50S ribosomal protein L34 |
| OG00027 | 4 | 4 | True | 0.5 | CBH40295.1 | AAP56358.2 | AAC72485.1 | AAZ44758.1 |  | ribonuclease P protein component |
| OG00028 | 4 | 4 | True | 1 | CBH40297.1 | AAP56831.1 | AAC71492.1 | AAZ44337.2 |  | Lipoate protein ligase A |
| OG00029 | 4 | 4 | True | 1 | CBH40301.1 | AAP56444.2 | AAC71247.1 | AAZ44619.1 |  | DNA polymerase III alpha subunit |
| OG00030 | 4 | 4 | True | 1 | CBH40303.1 | AAP56711.2 | AAC71412.1 | AAZ44356.2 |  | Phenylalanyl tRNA Synthetase alpha chain (PheS) |
| OG00031 | 4 | 4 | True | 1 | CBH40304.1 | AAP56959.1 | AAC71315.1 | AAZ44218.2 |  | Uracil DNA glycosylase (Ung) |
| OG00032 | 4 | 4 | True | 0.8333 | CBH40305.1 | AAP56712.2 | AAC71413.1 | AAZ44357.1 |  | Phenylalanyl tRNA synthetase beta chain (PheT) |
| OG00033 | 4 | 4 | True | 1 | CBH40306.1 | AAP56640.2 | AAC71622.1 | AAZ44309.1 |  | Serine hydroxymethyltransferase (Serine methylase) (SHMT) |
| OG00034 | 4 | 4 | True | 1 | CBH40308.1 | AAP56629.2 | AAC71561.1 | AAZ44251.1 |  | Nitrogen fixation protein NifS |
| OG00035 | 4 | 4 | True | 0.5 | CBH40309.1 | AAP56630.1 | AAC71562.1 | AAZ44252.2 |  | conserved hypothetical protein |
| OG00036 | 4 | 4 | True | 0.8333 | CBH40310.1 | AAP56923.2 | AAC71585.1 | AAZ44135.2 |  | DNA polymerase IV |
| OG00037 | 4 | 4 | True | 1 | CBH40311.1 | AAP56767.2 | AAC71461.2 | AAZ44559.2 |  | bidomainal protein |
| OG00038 | 4 | 4 | True | 1 | CBH40315.1 | AAP57011.2 | AAC71239.1 | AAZ44108.1 |  | Fructose bisphosphate aldolase (Fba) |
| OG00039 | 4 | 4 | True | 1 | CBH40317.1 | AAP57014.1 | AAC71299.1 | AAZ44543.1 |  | 50S ribosomal protein L11 |
| OG00040 | 4 | 4 | True | 1 | CBH40318.1 | AAP57015.1 | AAC71300.1 | AAZ44542.1 |  | 50S ribosomal protein L1 |
| OG00041 | 4 | 4 | True | 1 | CBH40322.1 | AAP56668.2 | AAC71571.1 | AAZ44230.2 |  | tRNA/rRNA methyltransferase |
| OG00042 | 4 | 4 | True | 1 | CBH40325.1 | AAP56972.2 | AAC72462.1 | AAZ44177.1 |  | GTP binding protein |
| OG00043 | 4 | 4 | True | 1 | CBH40328.1 | AAP57065.1 | AAC71304.1 | AAZ44188.2 |  | Prolipoprotein diacylglyceryl transferase |
| OG00044 | 4 | 4 | True | 1 | CBH40329.1 | AAP56811.2 | AAC71320.1 | AAZ44189.1 |  | thioredoxin reductase |
| OG00045 | 4 | 4 | True | 1 | CBH40331.1 | AAP56835.1 | AAC71496.1 | AAZ44203.1 |  | Pyruvate dehydrogenase E1 component, alpha subunit |
| OG00046 | 4 | 4 | True | 1 | CBH40332.1 | AAP56834.2 | AAC71495.1 | AAZ44204.1 |  | Pyruvate dehydrogenase E1 component, betasubunit |
| OG00047 | 4 | 4 | True | 1 | CBH40334.1 | AAP56833.1 | AAC71494.1 | AAZ44589.1 |  | dihydrolipoamide acetyltransferase |
| OG00048 | 4 | 4 | True | 1 | CBH40335.1 | AAP56832.1 | AAC71493.1 | AAZ44590.1 |  | dihydrolipoamide dehydrogenase |
| OG00049 | 4 | 4 | True | 1 | CBH40336.1 | AAP56880.2 | AAC72447.1 | AAZ44210.1 |  | 50S ribosomal protein L28 |
| OG00050 | 4 | 4 | True | 1 | CBH40337.1 | AAP56511.2 | AAC71245.1 | AAZ44335.2 |  | Conserved hypothetical protein |
| OG00051 | 4 | 4 | True | 1 | CBH40342.1 | AAP56865.1 | AAC71296.1 | AAZ44586.1 |  | Oligopeptide ABC transporter system, permeaseprotein (OppC) |
| OG00052 | 4 | 4 | True | 1 | CBH40343.1 | AAP56864.2 | AAC71297.1 | AAZ44585.1 |  | Oligopeptide ABC transporter, ATP bindingprotein (OppD) |
| OG00053 | 4 | 4 | True | 1 | CBH40344.1 | AAP56863.2 | AAC71298.1 | AAZ44584.2 |  | Oligopeptide ABC transporter, ATP bindingprotein (OppF) |
| OG00054 | 4 | 4 | True | 1 | CBH40349.1 | AAP56490.2 | AAC71624.1 | AAZ44662.1 |  | ribose 5-phosphate isomerase B |
| OG00055 | 4 | 4 | True | 1 | CBH40350.1 | AAP56746.2 | AAC71618.1 | AAZ44247.1 |  | Hypothetical protein MAGa1190 |
| OG00056 | 4 | 4 | True | 1 | CBH40352.1 | AAP56744.2 | AAC71615.2 | AAZ44245.1 |  | Conserved hypothetical protein |
| OG00057 | 4 | 4 | True | 1 | CBH40353.1 | AAP56933.2 | AAC71268.1 | AAZ44244.1 |  | cytidine deaminase |
| OG00058 | 4 | 4 | True | 1 | CBH40354.1 | AAP56743.1 | AAC71614.1 | AAZ44243.1 |  | GTP-binding protein Era |
| OG00059 | 4 | 4 | True | 1 | CBH40355.1 | AAP56795.2 | AAC71546.1 | AAZ44742.1 |  | XAA PRO aminopeptidase |
| OG00060 | 4 | 4 | True | 1 | CBH40356.1 | AAP56571.1 | AAC71505.1 | AAZ44469.1 |  | prolyl-tRNA synthetase |
| OG00061 | 4 | 4 | True | 1 | CBH40362.1 | AAP56819.2 | AAC71258.1 | AAZ44630.1 |  | Spermidine/putrescine ABC transporterATP binding protein PotA |
| OG00062 | 4 | 4 | True | 1 | CBH40363.1 | AAP56818.2 | AAC71259.1 | AAZ44629.2 |  | Spermidine/putrescine ABC transporter permeaseprotein PotB |
| OG00063 | 4 | 4 | True | 1 | CBH40364.1 | AAP56817.2 | AAC71260.1 | AAZ44628.1 |  | Spermidine/putrescine ABC transporter permeaseprotein PotC |
| OG00064 | 4 | 4 | True | 0.8333 | CBH40366.1 | AAP56498.1 | AAC71589.1 | AAZ44358.1 |  | 50S ribosomal protein L32 |
| OG00065 | 4 | 4 | True | 1 | CBH40372.1 | AAP56918.2 | AAC71557.1 | AAZ44754.1 |  | valyl-tRNA synthetase |
| OG00066 | 4 | 4 | True | 1 | CBH40375.1 | AAP56837.2 | AAC71582.1 | AAZ44591.1 |  | acetate kinase |
| OG00067 | 4 | 4 | True | 1 | CBH40377.1 | AAP56919.2 | AAC71558.1 | AAZ44532.2 |  | GTP binding protein engB |
| OG00068 | 4 | 4 | True | 1 | CBH40379.1 | AAP56829.1 | AAC71435.1 | AAZ44214.1 |  | pyruvate kinase |
| OG00069 | 4 | 4 | True | 1 | CBH40381.1 | AAP56889.2 | AAC71527.1 | AAZ44157.1 |  | Chaperone protein dnaK |
| OG00070 | 4 | 4 | True | 1 | CBH40391.1 | AAP56723.2 | AAC71459.1 | AAZ44236.2 |  | Trigger factor |
| OG00071 | 4 | 4 | True | 1 | CBH40397.1 | AAP56583.2 | AAC71483.1 | AAZ44666.1 |  | DNA polymerase I: 5' 3' exonuclease domain |
| OG00072 | 4 | 4 | True | 1 | CBH40398.1 | AAP56582.1 | AAC71482.1 | AAZ44667.1 |  | DNA polymerase III, alpha subunit |
| OG00073 | 4 | 4 | True | 1 | CBH40404.1 | AAP56993.2 | AAC71606.1 | AAZ44097.2 |  | Glucose inhibited division protein A |
| OG00075 | 4 | 4 | True | 1 | CBH40411.1 | AAP56770.2 | AAC71421.1 | AAZ44124.1 |  | Topoisomerase IV subunit B |
| OG00076 | 4 | 4 | True | 1 | CBH40412.1 | AAP56769.2 | AAC71422.1 | AAZ44123.1 |  | Topoisomerase IV subunit A |
| OG00077 | 4 | 4 | True | 1 | CBH40416.1 | AAP56994.1 | AAC71607.1 | AAZ44738.1 |  | Methyltransferase GidB (Glucose inhibiteddivision protein B) |
| OG00078 | 4 | 4 | True | 1 | CBH40417.1 | AAP56925.2 | AAC71275.2 | AAZ44737.2 |  | ribose-phosphate pyrophosphokinase |
| OG00079 | 4 | 4 | True | 1 | CBH40422.1 | AAP56380.2 | AAC71284.1 | AAZ44512.1 |  | transketolase |
| OG00080 | 4 | 4 | True | 1 | CBH40423.1 | AAP56625.2 | AAC71576.1 | AAZ44689.1 |  | inorganic pyrophosphatase |
| OG00081 | 4 | 4 | True | 1 | CBH40428.1 | AAP56857.1 | AAC71349.1 | AAZ44437.1 |  | HIT like protein (Cell cycle regulation) |
| OG00082 | 4 | 4 | True | 0.6667 | CBH40430.1 | AAP56796.1 | AAC71547.1 | AAZ44741.1 |  | 50S ribosomal protein L33 |
| OG00083 | 4 | 4 | True | 1 | CBH40433.1 | AAP56521.2 | AAC71519.1 | AAZ44102.1 |  | Cell division protein FtsY |
| OG00084 | 4 | 4 | True | 1 | CBH40435.1 | AAP56507.1 | AAC71237.1 | AAZ44495.1 |  | methionyl-tRNA synthetase |
| OG00085 | 4 | 4 | True | 1 | CBH40437.1 | AAP56808.2 | AAC71322.1 | AAZ44127.2 |  | Ribonuclease R (VacB like (Shigella flexneri) ribonuclease II) |
| OG00086 | 4 | 4 | True | 1 | CBH40439.1 | AAP56990.1 | AAC71325.1 | AAZ44240.1 |  | guanylate kinase |
| OG00087 | 4 | 4 | True | 1 | CBH40442.1 | AAP56987.1 | AAC71328.1 | AAZ44239.1 |  | GTPase EngC |
| OG00088 | 4 | 4 | True | 1 | CBH40443.1 | AAP56985.2 | AAC71330.1 | AAZ44238.2 |  | ribulose-phosphate 3-epimerase |
| OG00089 | 4 | 4 | True | 1 | CBH40452.1 | AAP56669.2 | AAC71570.2 | AAZ44122.2 |  | isoleucyl-tRNA synthetase |
| OG00090 | 4 | 4 | True | 1 | CBH40455.1 | AAP56954.1 | AAC71583.2 | AAZ44504.1 |  | Holliday junction DNA helicase ruvA |
| OG00091 | 4 | 4 | True | 1 | CBH40456.1 | AAP56953.1 | AAC71584.1 | AAZ44505.2 |  | Holliday junction DNA helicase ruvB |
| OG00092 | 4 | 4 | True | 1 | CBH40461.1 | AAP56432.1 | AAC71648.1 | AAZ44194.1 |  | 30S ribosomal protein S15 |
| OG00094 | 4 | 4 | True | 0.6667 | CBH40469.1 | AAP56962.1 | AAC71311.1 | AAZ44728.1 |  | 50S ribosomal protein L9 |
| OG00095 | 4 | 4 | True | 1 | CBH40470.1 | AAP56961.1 | AAC71312.2 | AAZ44727.1 |  | Replicative DNA helicase |
| OG00096 | 4 | 4 | True | 1 | CBH40471.1 | AAP56839.2 | AAC71364.1 | AAZ44726.1 |  | Hemolysin related protein |
| OG00097 | 4 | 4 | True | 1 | CBH40487.1 | AAP56873.1 | AAC71288.1 | AAZ44145.2 |  | 30S ribosomal protein S2 |
| OG00098 | 4 | 4 | True | 1 | CBH40488.1 | AAP56438.2 | AAC72454.1 | AAZ44146.1 |  | Elongation factor Ts (EF Ts) |
| OG00099 | 4 | 4 | True | 1 | CBH40491.1 | AAP56836.1 | AAC71497.2 | AAZ44172.1 |  | NADH oxidase |
| OG00100 | 4 | 4 | True | 1 | CBH40494.1 | AAP56740.2 | AAC71470.1 | AAZ44149.1 |  | DNA primase |
| OG00101 | 4 | 4 | True | 1 | CBH40495.1 | AAP56741.2 | AAC71471.1 | AAZ44148.2 |  | glycyl-tRNA synthetase |
| OG00102 | 4 | 4 | True | 0.8333 | CBH40497.1 | AAP56568.1 | AAC71510.1 | AAZ44444.1 |  | Alkylphosphonate ABC transporter,substrate binding protein, predicted lipoprotein |
| OG00103 | 4 | 4 | True | 1 | CBH40498.1 | AAP56569.1 | AAC71511.1 | AAZ44445.1 |  | ABC transporter, ATP binding protein |
| OG00104 | 4 | 4 | True | 1 | CBH40499.1 | AAP56570.1 | AAC71512.1 | AAZ44446.1 |  | Alkylphosphonate ABC transporter, permeaseprotein |
| OG00105 | 4 | 4 | True | 1 | CBH40501.1 | AAP56381.1 | AAC71290.1 | AAZ44176.1 |  | Preprotein translocase SecA subunit |
| OG00106 | 4 | 4 | True | 1 | CBH40503.1 | AAP56984.1 | AAC71340.1 | AAZ44366.2 |  | DNA topoisomerase I |
| OG00107 | 4 | 4 | True | 1 | CBH40506.1 | AAP56963.1 | AAC71310.1 | AAZ44376.2 |  | 30S ribosomal protein S18 |
| OG00108 | 4 | 4 | True | 1 | CBH40507.1 | AAP56810.1 | AAC71321.1 | AAZ44687.2 |  | conserved hypothetical protein |
| OG00109 | 4 | 4 | True | 1 | CBH40510.1 | AAP57050.2 | AAC71474.1 | AAZ44349.2 |  | DNA ligase |
| OG00112 | 4 | 4 | True | 1 | CBH40552.1 | AAP56730.2 | AAC71464.1 | AAZ44502.2 |  | ATP dependent helicase |
| OG00113 | 4 | 4 | True | 1 | CBH40555.1 | AAP56589.2 | AAC71331.1 | AAZ44500.1 |  | asparaginyl-tRNA synthetase |
| OG00114 | 4 | 4 | True | 1 | CBH40558.1 | AAP56807.1 | AAC71323.2 | AAZ44571.2 |  | conserved hypothetical protein |

… 154 more rows in the TSV file.

## Largest groups

| group | size | n_proteomes | single_copy | density | M_agalactiae | M_gallisepticum | M_genitalium | M_hyopneumoniae | gene | product |
|---|---|---|---|---|---|---|---|---|---|---|
| OG00001 | 10 | 4 | False | 0.2222 | CBH40754.1,CBH40939.1,CBH40989.1 | AAP56899.2,AAP56970.1 | AAC71343.1,AAC71487.1 | AAZ44434.1,AAZ44519.2,AAZ44568.1 |  | Conserved hypothetical protein |
| OG00002 | 7 | 4 | False | 0.3333 | CBH40241.1,CBH40741.1 | AAP56562.1,AAP56683.1 | AAC71532.1,AAC71551.1 | AAZ44221.2 |  | Esterase/lipase |
| OG00003 | 7 | 4 | False | 0.2857 | CBH40347.1,CBH40671.1,CBH41050.1 | AAP56973.1 | AAC72453.1,AAC72463.1 | AAZ44222.2 |  | Conserved hypothetical protein |
| OG00004 | 6 | 4 | False | 0.4667 | CBH40272.1,CBH40341.1 | AAP56870.1 | AAC71295.1 | AAZ44299.1,AAZ44587.2 |  | Oligopeptide ABC transporter, permease protein(OppB) |
| OG00005 | 6 | 4 | False | 0.4667 | CBH41057.1 | AAP56372.1,AAP56605.1 | AAC71283.1,AAC72487.1 | AAZ44535.2 |  | ABC transporter, ATP-binding protein |
| OG00006 | 6 | 2 | False | 0.3333 |  | AAP56616.1 |  | AAZ44418.1,AAZ44578.1,AAZ44603.1,AAZ44636.1,AAZ44649.1 |  | putative ISMHp1 transposase |
| OG00007 | 5 | 4 | False | 0.6 | CBH40374.1,CBH40749.1 | AAP56971.2 | AAC71521.1 | AAZ44592.1 |  | Phosphate acetyltransferase(Phosphotransacetylase) |
| OG00008 | 5 | 3 | False | 0.4 | CBH40512.1,CBH40539.1 | AAP57047.2,AAP57056.2 |  | AAZ44706.2 |  | Conserved hypothetical protein, predictedlipoprotein |
| OG00009 | 5 | 3 | False | 0.6 | CBH40531.1,CBH40712.1,CBH40896.1 |  | AAC71366.1 | AAZ44185.2 |  | CDSF |
| OG00010 | 5 | 4 | False | 0.4 | CBH40818.1 | AAP56493.1,AAP56771.2 | AAC71578.1 | AAZ44161.1 |  | DNA binding histone like protein HU |
| OG00011 | 4 | 4 | True | 1 | CBH40238.1 | AAP56353.1 | AAC72490.1 | AAZ44095.2 |  | chromosomal replication initiator protein DnaA |
| OG00012 | 4 | 4 | True | 0.6667 | CBH40239.1 | AAP57076.2 | AAC71217.2 | AAZ44096.1 |  | DNA polymerase III, beta chain |
| OG00013 | 4 | 4 | True | 1 | CBH40251.1 | AAP56939.2 | AAC71337.1 | AAZ44691.2 |  | ABC transporter, ATP binding protein, P59 |
| OG00014 | 4 | 4 | True | 0.6667 | CBH40252.1 | AAP56938.1 | AAC71338.1 | AAZ44692.1 |  | Sugar ABC transporter Permease |
| OG00015 | 4 | 4 | True | 1 | CBH40253.1 | AAP56937.2 | AAC71339.1 | AAZ44693.2 |  | Sugar ABC transporter permease protein |
| OG00016 | 4 | 4 | True | 1 | CBH40275.1 | AAP57029.2 | AAC71473.1 | AAZ44724.2 |  | cysteinyl-tRNA synthetase |
| OG00017 | 4 | 4 | True | 1 | CBH40276.1 | AAP57028.1 | AAC71472.1 | AAZ44723.1 |  | tRNA/rRNA methyltransferase |
| OG00018 | 4 | 4 | True | 0.5 | CBH40280.1 | AAP56997.2 | AAC71270.1 | AAZ44720.1 |  | Transcription antitermination protein (NusG) |
| OG00019 | 4 | 4 | True | 1 | CBH40282.1 | AAP56439.2 | AAC72455.1 | AAZ44622.1 |  | uridylate kinase |
| OG00020 | 4 | 4 | True | 1 | CBH40283.1 | AAP56440.2 | AAC72456.1 | AAZ44621.2 |  | ribosome recycling factor |
| OG00021 | 4 | 4 | True | 1 | CBH40287.1 | AAP56360.2 | AAC72483.1 | AAZ44735.2 |  | dimethyladenosine transferase |
| OG00022 | 4 | 4 | True | 1 | CBH40288.1 | AAP57068.2 | AAC71225.1 | AAZ44736.2 |  | Conserved Hypothetical protein, Putative deoxyribonuclease (YabD) Deoxyribonuclease (TatD) |
| OG00023 | 4 | 4 | True | 1 | CBH40289.1 | AAP57069.2 | AAC71224.1 | AAZ44296.1 |  | TRNA modification GTPase (TrmE) |
| OG00024 | 4 | 4 | True | 1 | CBH40291.1 | AAP56661.1 | AAC71523.1 | AAZ44125.1 |  | Glyceraldehyde 3 phosphate dehydrogenase(GAPDH) |
| OG00025 | 4 | 4 | True | 1 | CBH40292.1 | AAP57072.2 | AAC71221.1 | AAZ44334.2 |  | seryl-tRNA synthetase |
| OG00026 | 4 | 4 | True | 1 | CBH40294.1 | AAP56357.1 | AAC72486.1 | AAZ44759.1 |  | 50S ribosomal protein L34 |
| OG00027 | 4 | 4 | True | 0.5 | CBH40295.1 | AAP56358.2 | AAC72485.1 | AAZ44758.1 |  | ribonuclease P protein component |
| OG00028 | 4 | 4 | True | 1 | CBH40297.1 | AAP56831.1 | AAC71492.1 | AAZ44337.2 |  | Lipoate protein ligase A |
| OG00029 | 4 | 4 | True | 1 | CBH40301.1 | AAP56444.2 | AAC71247.1 | AAZ44619.1 |  | DNA polymerase III alpha subunit |
| OG00030 | 4 | 4 | True | 1 | CBH40303.1 | AAP56711.2 | AAC71412.1 | AAZ44356.2 |  | Phenylalanyl tRNA Synthetase alpha chain (PheS) |
| OG00031 | 4 | 4 | True | 1 | CBH40304.1 | AAP56959.1 | AAC71315.1 | AAZ44218.2 |  | Uracil DNA glycosylase (Ung) |
| OG00032 | 4 | 4 | True | 0.8333 | CBH40305.1 | AAP56712.2 | AAC71413.1 | AAZ44357.1 |  | Phenylalanyl tRNA synthetase beta chain (PheT) |
| OG00033 | 4 | 4 | True | 1 | CBH40306.1 | AAP56640.2 | AAC71622.1 | AAZ44309.1 |  | Serine hydroxymethyltransferase (Serine methylase) (SHMT) |
| OG00034 | 4 | 4 | True | 1 | CBH40308.1 | AAP56629.2 | AAC71561.1 | AAZ44251.1 |  | Nitrogen fixation protein NifS |
| OG00035 | 4 | 4 | True | 0.5 | CBH40309.1 | AAP56630.1 | AAC71562.1 | AAZ44252.2 |  | conserved hypothetical protein |
| OG00036 | 4 | 4 | True | 0.8333 | CBH40310.1 | AAP56923.2 | AAC71585.1 | AAZ44135.2 |  | DNA polymerase IV |
| OG00037 | 4 | 4 | True | 1 | CBH40311.1 | AAP56767.2 | AAC71461.2 | AAZ44559.2 |  | bidomainal protein |
| OG00038 | 4 | 4 | True | 1 | CBH40315.1 | AAP57011.2 | AAC71239.1 | AAZ44108.1 |  | Fructose bisphosphate aldolase (Fba) |
| OG00039 | 4 | 4 | True | 1 | CBH40317.1 | AAP57014.1 | AAC71299.1 | AAZ44543.1 |  | 50S ribosomal protein L11 |
| OG00040 | 4 | 4 | True | 1 | CBH40318.1 | AAP57015.1 | AAC71300.1 | AAZ44542.1 |  | 50S ribosomal protein L1 |

## Reproducibility

```json
{
  "tool": "orthologfinder 0.1.0",
  "command": "orthologfinder groups data/mycoplasma/M_agalactiae.faa.gz data/mycoplasma/M_gallisepticum.faa.gz data/mycoplasma/M_genitalium.faa.gz data/mycoplasma/M_hyopneumoniae.faa.gz --hits-dir data/hits -o examples/mycoplasma_groups",
  "python": "3.13.18",
  "biopython": "1.88",
  "pandas": "3.1.2",
  "numpy": "2.5.5",
  "search": "precomputed tabular hits",
  "parameters": {
    "evalue": 1e-05,
    "min_identity": 0.0,
    "min_coverage": 0.5,
    "tie_tolerance": 0.0,
    "search_evalue": 0.001,
    "max_targets": 50,
    "sensitive": true
  },
  "inputs": [
    {
      "name": "M_agalactiae",
      "file": "M_agalactiae.faa.gz",
      "format": "fasta",
      "proteins": 820,
      "sha256": "71bcbb1957c1423acd1199df9f7d4854af2b983a5206c4429ec79fbdbd586768"
    },
    {
      "name": "M_gallisepticum",
      "file": "M_gallisepticum.faa.gz",
      "format": "fasta",
      "proteins": 763,
      "sha256": "887c06ff4ac82da8baa07b293460d3307c9e51d2c0efa3733f5c7cb7ac8a935c"
    },
    {
      "name": "M_genitalium",
      "file": "M_genitalium.faa.gz",
      "format": "fasta",
      "proteins": 476,
      "sha256": "5c974cd96e4394fb87ea79cad04c513b96fed4af13f8c7f0650bc0a7359172dd"
    },
    {
      "name": "M_hyopneumoniae",
      "file": "M_hyopneumoniae.faa.gz",
      "format": "fasta",
      "proteins": 674,
      "sha256": "9d8092ed56b2a9a0534be4b0ac4d62c40af1ce241740b1bd78238965e029bfc9"
    }
  ]
}
```
