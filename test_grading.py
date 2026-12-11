import csv
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from report import REPORT_FIELDS, build, candidate_sort_key, grade, is_priority_candidate, legacy, validate_discovery_semantics
import batch_visualize_coverage as coverage_batch
import visualize_composition as composition_figs


class GradingTests(unittest.TestCase):
 def test_conflict_overrides_support(self):self.assertEqual(grade('nt;protein','cellular',True)[0],'D_conflicting')
 def test_mapping_required_for_A(self):self.assertEqual(grade('nt;protein','viral',False)[0],'B_supported')
 def test_A(self):self.assertEqual(grade('nt;protein','viral',True)[0],'A_supported')
 def test_domain_only(self):self.assertEqual(grade('RdRP_domain','no_hit',False)[0],'C_provisional')
 def test_unclassified(self):self.assertEqual(grade('nt;protein','unclassified',True)[0],'B_supported')


class VmrAccessionTests(unittest.TestCase):
 def test_uniprot_fragments_are_not_accessions(self):
  text='tr|A0A8S5TBU1|A0A8S5TBU1_9CAUD 30S ribosomal protein S4'
  self.assertEqual(legacy.extract_accessions(text),[])

 def test_supported_accessions_preserve_order(self):
  text='NC_001477.1; L: AJ410618; RNA3: AB771723; NC_001477.1'
  self.assertEqual(legacy.extract_accessions(text),['NC_001477.1','NC_001477','AJ410618','AB771723'])

 def test_accession_join_uses_nucleotide_hit_only(self):
  accession={'AB123456':{'dsRNA'}}
  accession_host={'AB123456':{'plants'}}
  maps=(accession,{},{},{},accession_host,{},{},{})
  rows=[{'best_nt_hit':'','best_protein_hit':'sp|P12345| protein AB123456','putative_virus':'Unknown'}]
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual(rows[0]['genome_composition'],'')
  self.assertEqual(rows[0]['host_source'],'')

 def test_nucleotide_accession_join_still_works(self):
  accession={'AB123456':{'dsRNA'}}
  accession_host={'AB123456':{'plants'}}
  maps=(accession,{},{},{},accession_host,{},{},{})
  rows=[{'best_nt_hit':'AB123456 | example virus','best_protein_hit':'','putative_virus':'Unknown'}]
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual(rows[0]['genome_composition'],'dsRNA')
  self.assertEqual(rows[0]['plant_virus_status'],'plant virus')


class DiscoverySemanticTests(unittest.TestCase):
 def write_tsv(self,path,fields,rows):
  with Path(path).open('w',encoding='utf-8',newline='') as handle:
   writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t')
   writer.writeheader();writer.writerows(rows)

 def fixture(self,root,evidence='nt;protein',competition='viral',competitive_evalue='1e-20'):
  root=Path(root)
  nt=['q1','AB123456','1000','1000','90','400','40','40','40','0','0','1','400','1','400','1e-20','300']
  aa=['q1','P1','1000','300','50','120','36','0','0','1','360','1','120','1e-20','100']
  (root/'blastn.tsv').write_text('\t'.join(nt)+'\n',encoding='utf-8')
  (root/'blastx.tsv').write_text('\t'.join(aa)+'\n',encoding='utf-8')
  self.write_tsv(root/'domain_evidence.tsv',['query_id','orf_id','model','accession','i_evalue','hmm_coverage','aa_start','aa_end'],[])
  comp={'query_id':'q1','subject_id':'P1','bitscore':'100','evalue':competitive_evalue,'qstart':'1','qend':'360','classification':'viral','annotation':'','taxid':'1','lineage':'Viruses','scientific_name':'Example virus','mapping_status':'matched','taxonomy_source':'test'}
  self.write_tsv(root/'competitive_annotated.tsv',list(comp),[comp])
  row={'query_id':'q1','length':'1000','retained':'1','evidence':evidence,'competitive_best_class':competition,'mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'}
  return [dict(row)],[dict(row)]

 def test_consistent_files_pass(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp)
   best,checks=validate_discovery_semantics(Path(tmp),rows,audit)
  self.assertEqual(set(best),{('q1','nt'),('q1','protein')})
  self.assertTrue(checks['evidence_consistent'])
  self.assertTrue(checks['competition_consistent'])

 def test_evidence_mismatch_fails(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp,evidence='nt')
   with self.assertRaisesRegex(ValueError,'evidence mismatch'):
    validate_discovery_semantics(Path(tmp),rows,audit)

 def test_competition_mismatch_fails(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp,competition='cellular')
   with self.assertRaisesRegex(ValueError,'competition mismatch'):
    validate_discovery_semantics(Path(tmp),rows,audit)

 def test_candidate_must_match_audit_row(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp)
   rows[0]['mapping_status']='not_requested'
   with self.assertRaisesRegex(ValueError,'Candidate/audit row mismatch'):
    validate_discovery_semantics(Path(tmp),rows,audit)

 def test_invalid_domain_threshold_fails(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp)
   domain={'query_id':'q1','orf_id':'orf1','model':'RdRP','accession':'PF00000','i_evalue':'1','hmm_coverage':'0.1','aa_start':'1','aa_end':'100'}
   self.write_tsv(Path(tmp)/'domain_evidence.tsv',list(domain),[domain])
   with self.assertRaisesRegex(ValueError,'domain_evidence.*threshold'):
    validate_discovery_semantics(Path(tmp),rows,audit)

 def test_invalid_competitive_evalue_fails(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp,competitive_evalue='1')
   with self.assertRaisesRegex(ValueError,'competitive_annotated.*threshold'):
    validate_discovery_semantics(Path(tmp),rows,audit)

 def test_nonretained_contig_with_qualifying_hit_fails(self):
  with tempfile.TemporaryDirectory() as tmp:
   rows,audit=self.fixture(tmp)
   extra=dict(audit[0]);extra['query_id']='q2';extra['retained']='0';extra['evidence']=''
   audit.append(extra)
   nt=['q2','AB999999','1000','1000','90','400','40','40','40','0','0','1','400','1','400','1e-20','300']
   with (Path(tmp)/'blastn.tsv').open('a',encoding='utf-8') as handle:
    handle.write('\t'.join(nt)+'\n')
   with self.assertRaisesRegex(ValueError,'Audit evidence mismatch'):
    validate_discovery_semantics(Path(tmp),rows,audit)


class GradeRequiresNucleotideTests(unittest.TestCase):
 def test_protein_plus_rdrp_domain_is_not_A(self):
  # BLASTX and the RdRp HMM usually hit the same polymerase region.
  self.assertEqual(grade('protein;RdRP_domain','viral',True)[0],'B_supported')

 def test_nt_plus_protein_is_still_A(self):
  self.assertEqual(grade('nt;protein','viral',True)[0],'A_supported')

 def test_nt_plus_domain_without_mapping_is_B(self):
  self.assertEqual(grade('nt;RdRP_domain','viral',False)[0],'B_supported')

 def test_conflict_still_overrides_new_rule(self):
  self.assertEqual(grade('nt;protein','cellular',True)[0],'D_conflicting')


class VmrNameCleaningTests(unittest.TestCase):
 def test_complete_genome_suffix(self):
  text='NC_009087.2 | Chrysanthemum virus B, complete genome'
  self.assertEqual(legacy.clean_reference_name(text),'Chrysanthemum virus B')

 def test_isolate_and_complete_cds(self):
  text='NC_076803.1 | Plasmopara viticola lesion associated ourmia-like virus 74 isolate DMG-C_28482 RNA dependent RNA polymerase (QKR79_gp1) gene, complete cds'
  self.assertEqual(legacy.clean_reference_name(text),'Plasmopara viticola lesion associated ourmia-like virus 74')

 def test_segment_isolate_combination(self):
  text='NC_017989.1 | Persimmon cryptic virus segment 1, isolate SSPI, complete genome'
  self.assertEqual(legacy.clean_reference_name(text),'Persimmon cryptic virus')

 def test_strain_and_segment(self):
  text='NC_028385.1 | Wuhan aphid virus 1 strain WHYC-1 segment 4, complete sequence'
  self.assertEqual(legacy.clean_reference_name(text),'Wuhan aphid virus 1')

 def test_parenthesized_strain(self):
  self.assertEqual(legacy.clean_reference_name('Tobacco mosaic virus (strain O)'),'Tobacco mosaic virus')

 def test_word_isolate_in_real_name_is_not_truncated(self):
  self.assertEqual(legacy.clean_reference_name('Grapevine isolate virus'),'Grapevine isolate virus')

 def test_uniprot_fragment_stays_unresolved(self):
  text='tr|A0A8S5TBU1|A0A8S5TBU1_9CAUD 30S ribosomal protein S4'
  self.assertEqual(legacy.extract_accessions(text),[])
  maps=({},{},{},{},{},{},{},{})
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   rows=[{'best_nt_hit':text,'best_protein_hit':'','putative_virus':'Unknown'}]
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual(rows[0]['genome_composition'],'')

 def test_cleaned_nt_name_resolves_vmr(self):
  key=legacy.normalize_name('Chrysanthemum virus B')
  maps=({},{key:{'ssRNA(+)'}},{},{},{},{key:{'plants'}},{},{})
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   rows=[{'best_nt_hit':'NC_009087.2 | Chrysanthemum virus B, complete genome','best_protein_hit':'','putative_virus':'Unknown'}]
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual(rows[0]['genome_composition'],'ssRNA(+)')
  self.assertEqual(rows[0]['baltimore_group'],'IV')
  self.assertEqual(rows[0]['plant_virus_status'],'plant virus')

 def test_ambiguous_cleaned_name_is_not_used(self):
  key=legacy.normalize_name('Wuhan aphid virus 1')
  maps=({},{key:{'ssRNA(+)','dsRNA'}},{},{},{},{},{},{})
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   rows=[{'best_nt_hit':'NC_028385.1 | Wuhan aphid virus 1 strain WHYC-1 segment 4, complete sequence','best_protein_hit':'','putative_virus':'Unknown'}]
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual(rows[0]['genome_composition'],'')


class GenomeTypeMappingTests(unittest.TestCase):
 def test_ambisense_ssdna_type_and_baltimore(self):
  for value in ('ssDNA(+/-)','ssDNA(-/+)'):
   self.assertEqual(legacy.genome_type_cn(value),'单链DNA病毒')
   self.assertEqual(legacy.baltimore_group(value),'II')

 def test_existing_mappings_unchanged(self):
  self.assertEqual(legacy.baltimore_group('dsRNA'),'III')
  self.assertEqual(legacy.baltimore_group('dsDNA-RT'),'VII')
  self.assertEqual(legacy.baltimore_group('unknown genome'),'')


class CandidateLabelTests(unittest.TestCase):
 def test_nt_only_is_nucleotide_supported(self):
  row={'evidence':'nt','best_nt_hit':'NC_007346.1 | Emiliania huxleyi virus 86, complete genome','best_protein_hit':'','blastx_anno':''}
  self.assertEqual(legacy.infer_segment_or_protein(row),'Nucleotide-supported candidate')

 def test_rdrp_domain_only_is_labelled_correctly(self):
  row={'evidence':'RdRP_domain','best_nt_hit':'','best_protein_hit':'','blastx_anno':''}
  self.assertEqual(legacy.infer_segment_or_protein(row),'RdRP-domain-only candidate')

 def test_protein_keyword_takes_priority(self):
  row={'evidence':'protein;RdRP_domain','best_protein_hit':'tr|X|Y','blastx_anno':'RNA-directed RNA polymerase OS=Example virus OX=1'}
  self.assertEqual(legacy.infer_segment_or_protein(row),'RdRP/replicase')

 def test_protein_hit_without_keyword(self):
  row={'evidence':'protein','best_protein_hit':'tr|X|Y','blastx_anno':'Uncharacterized protein OS=Example virus OX=1'}
  self.assertEqual(legacy.infer_segment_or_protein(row),'Best protein-supported candidate')

 def test_legacy_row_without_evidence_keeps_old_fallback(self):
  self.assertEqual(legacy.infer_segment_or_protein({'blastx_anno':'','blastn_hit':''}),'Best protein-supported candidate')

 def test_legacy_nt_hit_wins_over_non_keyword_protein_description(self):
  row={'blastx_anno':'hypothetical protein','blastn_hit':'NC_000000','best_protein_hit':''}
  self.assertEqual(legacy.infer_segment_or_protein(row),'Best nucleotide-supported candidate')

 def test_empty_evidence_is_unresolved(self):
  self.assertEqual(legacy.infer_segment_or_protein({'evidence':'','best_nt_hit':'','blastx_anno':''}),'Unresolved viral feature')


class ReferenceConcordanceTests(unittest.TestCase):
 def test_concordant_strain_variant(self):
  self.assertEqual(legacy.reference_name_concordance('Tobacco mosaic virus','Tobacco mosaic virus (strain O)'),'concordant')

 def test_discordant_references(self):
  self.assertEqual(legacy.reference_name_concordance('Chrysanthemum virus B','Chrysanthemum indicum carlavirus'),'discordant')
  self.assertEqual(legacy.reference_name_concordance('Petunia vein clearing virus','Aristotelia chilensis virus 1'),'discordant')

 def test_single_and_missing_references(self):
  self.assertEqual(legacy.reference_name_concordance('','Tobacco mosaic virus'),'single_reference')
  self.assertEqual(legacy.reference_name_concordance('',''),'unresolved')


class ZeroDepthCoverageTests(unittest.TestCase):
 def test_explicit_zero_creates_full_zero_series(self):
  values=coverage_batch.explicit_zero_depth_series({'length':'5000','mapq20_mean_depth':'0.0','mapq20_breadth_1x':'0.0'})
  self.assertEqual(len(values),5000)
  self.assertTrue(all(value==0 for value in values))

 def test_nonzero_or_blank_never_synthesizes(self):
  self.assertIsNone(coverage_batch.explicit_zero_depth_series({'length':'5000','mapq20_mean_depth':'12.0','mapq20_breadth_1x':'0.9'}))
  self.assertIsNone(coverage_batch.explicit_zero_depth_series({'length':'5000','mapq20_mean_depth':'','mapq20_breadth_1x':''}))
  self.assertIsNone(coverage_batch.explicit_zero_depth_series({'length':'0','mapq20_mean_depth':'0.0','mapq20_breadth_1x':'0.0'}))
  self.assertIsNone(coverage_batch.explicit_zero_depth_series({'length':'nan','mapq20_mean_depth':'0.0','mapq20_breadth_1x':'0.0'}))

 def test_zero_depth_contig_gets_figure_and_manifest_status(self):
  root=Path(__file__).resolve().parent
  with tempfile.TemporaryDirectory() as tmp:
   tmp=Path(tmp)
   fields=['query_id','contig_id','length','mapq20_mean_depth','mapq20_breadth_1x','evidence_grade','putative_virus','blastn_anno','blastx_anno']
   rows=[
    {'query_id':'zero_contig','contig_id':'zero_contig','length':'5000','mapq20_mean_depth':'0.0','mapq20_breadth_1x':'0.0','evidence_grade':'B_supported','putative_virus':'Tobacco mosaic virus','blastn_anno':'','blastx_anno':''},
    {'query_id':'explicit_rows_contig','contig_id':'explicit_rows_contig','length':'200','mapq20_mean_depth':'0.0','mapq20_breadth_1x':'0.0','evidence_grade':'B_supported','putative_virus':'Example virus','blastn_anno':'','blastx_anno':''},
    {'query_id':'missing_contig','contig_id':'missing_contig','length':'3000','mapq20_mean_depth':'8.0','mapq20_breadth_1x':'0.9','evidence_grade':'A_supported','putative_virus':'Example virus','blastn_anno':'','blastx_anno':''},
   ]
   with (tmp/'plot_candidates.tsv').open('w',encoding='utf-8',newline='') as handle:
    writer=csv.DictWriter(handle,fieldnames=fields,delimiter='\t')
    writer.writeheader();writer.writerows(rows)
   (tmp/'depth_mapq20.tsv').write_text(''.join('explicit_rows_contig\t%d\t0\n'%i for i in range(1,201)),encoding='utf-8')
   argv=['batch_visualize_coverage.py','--final-tsv',str(tmp/'plot_candidates.tsv'),'--depth',str(tmp/'depth_mapq20.tsv'),'--module',str(root/'legacy'/'visualize_coverage.py'),'--outdir',str(tmp/'coverage_plots'),'--no-pdf','--bins','10']
   with mock.patch('sys.argv',argv):
    coverage_batch.main()
   with (tmp/'coverage_plots'/'coverage_graphic_summary_manifest.tsv').open(encoding='utf-8') as handle:
    manifest=list(csv.DictReader(handle,delimiter='\t'))
   status={r['contig_id']:r['status'] for r in manifest}
   self.assertEqual(status,{'zero_contig':'ok_zero_depth','explicit_rows_contig':'ok_zero_depth','missing_contig':'skipped_no_depth'})
   html=(tmp/'coverage_plots'/'zero_contig.coverage_summary.html').read_text(encoding='utf-8')
   self.assertIn('zero depth',html)


class ReportSchemaAndTaxonomyTests(unittest.TestCase):
 def test_vmr_resolves_family_genus_and_taxon_tokens(self):
  key_cvb=legacy.normalize_name('Chrysanthemum virus B')
  key_gen=legacy.normalize_name('Deltapartitivirus')
  key_fam=legacy.normalize_name('Mimiviridae')
  maps=(
   {}, {key_cvb:{'ssRNA(+)'}}, {key_gen:{'dsRNA'}}, {},
   {}, {key_cvb:{'plants'}}, {}, {},
   {}, {key_cvb:{'Betaflexiviridae'}}, {key_gen:{'Partitiviridae'}}, {},
   {}, {key_cvb:{'Carlavirus'}}, {key_gen:{'Deltapartitivirus'}}, {},
   {key_fam:{'Mimiviridae'}},
  )
  rows=[
   {'best_nt_hit':'NC_009087.2 | Chrysanthemum virus B, complete genome','best_protein_hit':'','putative_virus':'Chrysanthemum virus B'},
   {'best_nt_hit':'','best_protein_hit':'tr|X|Y | RdRp OS=Cinnamomum chago deltapartitivirus 1','putative_virus':'Cinnamomum chago deltapartitivirus 1'},
   {'best_nt_hit':'','best_protein_hit':'tr|Z|W | Protein OS=Mimiviridae sp. ChoanoV1','putative_virus':'Mimiviridae sp. ChoanoV1'},
  ]
  with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
   legacy.annotate_with_vmr(rows,'unused.xlsx')
  self.assertEqual((rows[0]['virus_family'],rows[0]['virus_genus']),('Betaflexiviridae','Carlavirus'))
  self.assertEqual((rows[1]['virus_family'],rows[1]['virus_genus'],rows[1]['genome_composition']),('Partitiviridae','Deltapartitivirus','dsRNA'))
  self.assertEqual((rows[2]['virus_family'],rows[2]['virus_genus']),('Mimiviridae',''))

 def test_report_build_outputs_slim_sorted_schema_and_priority_table(self):
  import json
  with tempfile.TemporaryDirectory() as tmp:
   tmp=Path(tmp);src=tmp/'disc';out=tmp/'rep';src.mkdir()
   (src/'manifest.json').write_text(json.dumps({'status':'completed','hmm_policy':'curated_core_v1','competition_method':'regional_v1','evidence_policy_version':'1.0.0'}),encoding='utf-8')
   nt_rows=[
    ['q_a','NC_009087.2','5000','8855','96.42','2000','40','40','40','10','0','1','2000','1','2000','0.0','3000'],
   ]
   aa_rows=[
    ['q_d','P_CELL','9000','500','40.0','150','5','0','0','1','450','1','150','1e-20','120'],
    ['q_a','P_CVB','5000','2000','91.5','800','48','0','0','1','2400','1','800','0.0','1500'],
    ['q_nov','P_NOV','3000','1000','45.25','400','40','0','0','1','1200','1','400','1e-50','450'],
   ]
   (src/'blastn.tsv').write_text('\n'.join('\t'.join(r) for r in nt_rows)+'\n',encoding='utf-8')
   (src/'blastx.tsv').write_text('\n'.join('\t'.join(r) for r in aa_rows)+'\n',encoding='utf-8')
   def wt(path,fields,rows):
    with Path(path).open('w',encoding='utf-8',newline='') as h:
     w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
   wt(src/'domain_evidence.tsv',['query_id','orf_id','model','accession','i_evalue','hmm_coverage','aa_start','aa_end'],[
    {'query_id':'q_nov','orf_id':'orf1','model':'RdRP_1','accession':'PF00680.25','i_evalue':'1.5e-60','hmm_coverage':'0.85','aa_start':'10','aa_end':'300'},
   ])
   wt(src/'competitive_annotated.tsv',['query_id','subject_id','bitscore','evalue','qstart','qend','classification','annotation','taxid','lineage','scientific_name','mapping_status','taxonomy_source'],[
    {'query_id':'q_d','subject_id':'C1','bitscore':'500','evalue':'1e-50','qstart':'1','qend':'450','classification':'cellular','annotation':'','taxid':'1','lineage':'Eukaryota','scientific_name':'Plant','mapping_status':'matched','taxonomy_source':'t'},
    {'query_id':'q_a','subject_id':'V1','bitscore':'1500','evalue':'0','qstart':'1','qend':'2400','classification':'viral','annotation':'','taxid':'2','lineage':'Viruses','scientific_name':'CVB','mapping_status':'matched','taxonomy_source':'t'},
    {'query_id':'q_nov','subject_id':'V2','bitscore':'450','evalue':'1e-50','qstart':'1','qend':'1200','classification':'viral','annotation':'','taxid':'2','lineage':'Viruses','scientific_name':'Novel','mapping_status':'matched','taxonomy_source':'t'},
   ])
   fc_fields=['query_id','length','retained','evidence','competitive_best_class','mapping_status','host_status','interpretation']
   fc_rows=[
    {'query_id':'q_d','length':'9000','retained':'1','evidence':'protein','competitive_best_class':'cellular','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
    {'query_id':'q_nov','length':'3000','retained':'1','evidence':'RdRP_domain;protein','competitive_best_class':'viral','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
    {'query_id':'q_a','length':'5000','retained':'1','evidence':'nt;protein','competitive_best_class':'viral','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
   ]
   wt(src/'final_candidates.tsv',fc_fields,fc_rows)
   wt(src/'all_contigs_audit.tsv',fc_fields,fc_rows)
   wt(src/'coverage_mapq20.tsv',['query_id','length','mean_depth','breadth_1x','breadth_5x'],[
    {'query_id':'q_d','length':'9000','mean_depth':'50.12345','breadth_1x':'0.99','breadth_5x':'0.95'},
    {'query_id':'q_nov','length':'3000','mean_depth':'120.5','breadth_1x':'1.0','breadth_5x':'0.985'},
    {'query_id':'q_a','length':'5000','mean_depth':'800.0','breadth_1x':'1.0','breadth_5x':'0.999'},
   ])
   ntf=tmp/'nt.fa';ntf.write_text('>NC_009087.2 Chrysanthemum virus B, complete genome\nATGC\n',encoding='utf-8')
   aaf=tmp/'aa.fa';aaf.write_text('>P_CELL Kinase OS=Host virus\nM\n>P_CVB Replicase OS=Chrysanthemum virus B OX=1\nM\n>P_NOV RdRp OS=Unknown plant virus OX=2\nM\n',encoding='utf-8')
   vmr=tmp/'vmr.xlsx';vmr.write_bytes(b'dummy')
   key_cvb=legacy.normalize_name('Chrysanthemum virus B')
   maps=(
    {}, {key_cvb:{'ssRNA(+)'}}, {}, {},
    {}, {key_cvb:{'plants'}}, {}, {},
    {}, {key_cvb:{'Betaflexiviridae'}}, {}, {},
    {}, {key_cvb:{'Carlavirus'}}, {}, {},
    {},
   )
   with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
    val=build(src,out,vmr,ntf,aaf,'none',False,0.8,5.0)
   self.assertEqual(val['priority_candidates'],2)
   with (out/'annotated_candidates.tsv').open(encoding='utf-8') as h:
    r=csv.DictReader(h,delimiter='\t')
    cols=r.fieldnames
    ann=list(r)
   self.assertEqual(cols,REPORT_FIELDS)
   for removed in ('query_id','representative_query_id','mapping_status','blastx_anno','blastn_anno','candidate_name','group_id','baltimore_group','plant_virus_status','priority','grade_reason','virus_genome_type_cn'):
    self.assertNotIn(removed,cols)
   # Sorted: A (q_a) -> B/novelty (q_nov) -> D (q_d)
   self.assertEqual([x['contig_id'] for x in ann],['q_a','q_nov','q_d'])
   self.assertEqual(ann[0]['virus_family'],'Betaflexiviridae')
   self.assertEqual(ann[0]['virus_genus'],'Carlavirus')
   self.assertEqual(ann[0]['nt_pident'],'96.42')
   self.assertEqual(ann[0]['nt_align_len'],'2000')
   self.assertEqual(ann[0]['mapq20_breadth_5x'],'0.9990')
   self.assertEqual(ann[1]['protein_pident'],'45.25')
   self.assertEqual(ann[1]['protein_align_len'],'400')
   self.assertIn('RdRP_1 (cov=0.85',ann[1]['rdrp_hmm'])
   with (out/'priority_candidates.tsv').open(encoding='utf-8') as h:
    prio=list(csv.DictReader(h,delimiter='\t'))
   self.assertEqual([x['contig_id'] for x in prio],['q_a','q_nov'])
   # Composition chart works cleanly on the slimmed rows without baltimore_group/plant_virus_status
   fig,meta=composition_figs.build_figure(ann)
   self.assertIn('A/B/C candidates: 2',meta)

 def test_mapping_flag_detects_multimap_collapse(self):
  import json
  with tempfile.TemporaryDirectory() as tmp:
   tmp=Path(tmp);src=tmp/'disc';out=tmp/'rep';src.mkdir()
   (src/'manifest.json').write_text(json.dumps({'status':'completed','hmm_policy':'curated_core_v1','competition_method':'regional_v1','evidence_policy_version':'1.0.0'}),encoding='utf-8')
   nt_rows=[
    ['q_ok','NC_001367.1','6000','6395','99.0','5000','80','80','80','5','0','1','5000','1','5000','0.0','8000'],
    ['q_mm','NC_001367.1','6000','6395','99.0','5000','80','80','80','5','0','1','5000','1','5000','0.0','8000'],
    ['q_low','NC_001367.1','2000','6395','95.0','1500','75','75','75','5','0','1','1500','1','1500','0.0','2000'],
   ]
   aa_rows=[
    ['q_ok','P_TMV','6000','1600','99.0','1000','50','0','0','1','3000','1','1000','0.0','2000'],
    ['q_mm','P_TMV','6000','1600','99.0','1000','50','0','0','1','3000','1','1000','0.0','2000'],
    ['q_low','P_TMV','2000','1600','95.0','500','50','0','0','1','1500','1','500','0.0','900'],
   ]
   (src/'blastn.tsv').write_text('\n'.join('\t'.join(r) for r in nt_rows)+'\n',encoding='utf-8')
   (src/'blastx.tsv').write_text('\n'.join('\t'.join(r) for r in aa_rows)+'\n',encoding='utf-8')
   def wt(path,fields,rows):
    with Path(path).open('w',encoding='utf-8',newline='') as h:
     w=csv.DictWriter(h,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
   wt(src/'domain_evidence.tsv',['query_id','orf_id','model','accession','i_evalue','hmm_coverage','aa_start','aa_end'],[])
   wt(src/'competitive_annotated.tsv',['query_id','subject_id','bitscore','evalue','qstart','qend','classification','annotation','taxid','lineage','scientific_name','mapping_status','taxonomy_source'],[
    {'query_id':q,'subject_id':'V1','bitscore':'1500','evalue':'0','qstart':'1','qend':'1500','classification':'viral','annotation':'','taxid':'2','lineage':'Viruses','scientific_name':'TMV','mapping_status':'matched','taxonomy_source':'t'}
    for q in ('q_ok','q_mm','q_low')
   ])
   fc_fields=['query_id','length','retained','evidence','competitive_best_class','mapping_status','host_status','interpretation']
   fc_rows=[
    {'query_id':'q_ok','length':'6000','retained':'1','evidence':'nt;protein','competitive_best_class':'viral','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
    {'query_id':'q_mm','length':'6000','retained':'1','evidence':'nt;protein','competitive_best_class':'viral','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
    {'query_id':'q_low','length':'2000','retained':'1','evidence':'nt;protein','competitive_best_class':'viral','mapping_status':'completed','host_status':'undetermined','interpretation':'candidate_requires_validation'},
   ]
   wt(src/'final_candidates.tsv',fc_fields,fc_rows)
   wt(src/'all_contigs_audit.tsv',fc_fields,fc_rows)
   wt(src/'coverage_mapq20.tsv',['query_id','length','mean_depth','breadth_1x','breadth_5x'],[
    {'query_id':'q_ok','length':'6000','mean_depth':'500.0','breadth_1x':'0.99','breadth_5x':'0.98'},
    {'query_id':'q_mm','length':'6000','mean_depth':'10.9','breadth_1x':'0.275','breadth_5x':'0.15'},
    {'query_id':'q_low','length':'2000','mean_depth':'2.0','breadth_1x':'0.40','breadth_5x':'0.10'},
   ])
   wt(src/'coverage_all.tsv',['query_id','length','mean_depth','breadth_1x','breadth_5x'],[
    {'query_id':'q_ok','length':'6000','mean_depth':'510.0','breadth_1x':'0.99','breadth_5x':'0.98'},
    {'query_id':'q_mm','length':'6000','mean_depth':'78156.0','breadth_1x':'0.996','breadth_5x':'0.995'},
    {'query_id':'q_low','length':'2000','mean_depth':'2.5','breadth_1x':'0.45','breadth_5x':'0.10'},
   ])
   ntf=tmp/'nt.fa';ntf.write_text('>NC_001367.1 Tobacco mosaic virus, complete genome\nATGC\n',encoding='utf-8')
   aaf=tmp/'aa.fa';aaf.write_text('>P_TMV Replicase OS=Tobacco mosaic virus OX=1\nM\n',encoding='utf-8')
   vmr=tmp/'vmr.xlsx';vmr.write_bytes(b'dummy')
   maps=({}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {})
   with mock.patch.object(legacy,'load_vmr_genome_maps',return_value=maps):
    build(src,out,vmr,ntf,aaf,'none',False,0.8,5.0)
   with (out/'annotated_candidates.tsv').open(encoding='utf-8') as h:
    by_id={r['contig_id']:r for r in csv.DictReader(h,delimiter='\t')}
   self.assertEqual(by_id['q_ok']['evidence_grade'],'A_supported')
   self.assertEqual(by_id['q_ok']['mapping_flag'],'')
   self.assertEqual(by_id['q_mm']['evidence_grade'],'B_supported')
   self.assertEqual(by_id['q_mm']['mapping_flag'],'multimap_collapse (Q0_b1x=0.996, Q0_depth=78156.0)')
   self.assertEqual(by_id['q_low']['evidence_grade'],'B_supported')
   self.assertEqual(by_id['q_low']['mapping_flag'],'')


if __name__=='__main__':unittest.main()
