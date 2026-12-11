# lingrex / lingpy API 確認

- Python 3.13.18 / lingrex 1.4.2 / lingpy 2.6.14

## `lingrex.copar.CoPaR.__init__`

```
(self, wordlist, minrefs=3, ref='cogids', structure='structure', missing='Ø', gap='-', irregular='!?', **keywords)
```

Parse data regularly if the data has not been loaded from a pickled version.

## `lingrex.copar.CoPaR.get_sites`

```
(self)
```

Retrieve the alignment sites of interest for initial analysis.

## `lingrex.copar.CoPaR.cluster_sites`

```
(self, match_threshold=1, score_mode='pairs')
```

Cluster alignment sites using greedy clique cover.

## `lingrex.copar.CoPaR.sites_to_pattern`

```
(self, threshold=1)
```

Algorithm assigns alignment sites to patterns.

## `lingrex.copar.CoPaR.add_patterns`

```
(self, ref='patterns', irregular_patterns=False, proto=False, override=True)
```

Assign patterns to a new column in the word list.

## `lingrex.copar.CoPaR.irregular_patterns`

```
(self, accepted=2, matches=1, irregular_prefix='!')
```

Try to assign irregular patterns to accepted patterns.

## `lingrex.copar.CoPaR.predict_words`

```
(self, **kw)
```

Predict patterns for those cognate sets where we have missing data.

## `lingrex.copar.CoPaR.positions_from_prostrings`

```
(self, cogid, indices, alignment, structures)
```

Return positions matching from an alignment and user-defined prosodic strings

## `lingrex.copar.CoPaR.reflexes_from_pos`

```
(self, position, taxa, current_taxa, alignment, missing, irregular)
```

(docstring なし)

## `lingrex.copar.CoPaR.purity`

```
(self)
```

Compute the purity of the cluster analysis.

## `lingrex.copar.CoPaR.upper_bound`

```
(self)
```

Compute upper bound for clique partitioning following Bhasker 1991.

## `lingrex.copar.CoPaR.write_patterns`

```
(self, filename, proto=False, irregular_patterns=False)
```

(docstring なし)

## `lingrex.copar.compatible_columns`

```
(colA, colB, missing='Ø', gap='-')
```

Check for column compatibility.

## `lingrex.copar.consensus_pattern`

```
(patterns, missing='Ø')
```

Return consensus pattern of multiple patterns.

## `lingrex.copar.score_patterns`

```
(patterns, missing='Ø', mode='coverage')
```

Function gives a score for the overall number of reflexes.

## `lingrex.copar.density`

```
(wordlist, ref='cogid')
```

Compute the density of a wordlist.

## `lingpy.Alignments.__init__`

```
(self, infile, row='concept', col='doculect', conf='', modify_ref=False, _interactive=True, split_on_tones=False, ref='cogid', **keywords)
```

Parse data regularly if the data has not been loaded from a pickled version.

## `lingpy.Alignments.align`

```
(self, **keywords)
```

Carry out a multiple alignment analysis of the data.

## `lingpy.Wordlist.__init__`

```
(self, filename, row='concept', col='doculect', conf=None)
```

Parse data regularly if the data has not been loaded from a pickled version.

## `lingpy.LexStat.get_scorer`

```
(self, **keywords)
```

Create a scoring function based on sound correspondences.

## `lingpy.sequence.sound_classes.prosodic_string`

```
(string, _output=True, **keywords)
```

Create a prosodic string of the sonority profile of a sequence.

## 動作例

- prosodic_string(['a', 'w', 'o', 'ʃ', 'i']) = `XBYBZ`
- prosodic_string(['a', 'w', 'o', 'ʃ', 'i'], _output='cv') = `VCVCV`
