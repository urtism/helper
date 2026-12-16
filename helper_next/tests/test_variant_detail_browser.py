"""Real component: compact decoding and updates preserve the reader's view."""
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from helper_next.api import variants as api
from helper_variants import query, store
from test_clinvar_integration import install, at
from test_variant_query import query_store


def test_detail_updates_preserve_table_sections_and_focus_in_browser(tmp_path, monkeypatch):
    chrome = shutil.which("google-chrome")
    if chrome is None:
        pytest.skip("Chrome unavailable")
    database, sample, _ = query_store(tmp_path)
    install(tmp_path, monkeypatch, [at(1)])
    report = tmp_path / "results/POSTPROCESSING/quality/S1.quality.tsv"
    report.parent.mkdir(parents=True)
    report.write_text(
        "CHROM\tPOS\tID\tREF\tALT\tQC_Status\tFILTER\tFT\tQC_REVIEW\tAlleleBalance\tQD\tFS\tMQ\tBaseQRankSum\n"
        "chr1\t1\tS1\tA\tG\tFLAGGED\tQC_LOW_QD;QC_LOW_BASEQ_RANK_SUM\tQC_LOW_AF;QC_LOW_DP;QC_LOW_ALT_DEPTH;QC_LOW_GQ\t.\t0.1579\t1.5\t0.0\t50\t-3.5\n"
        "chr1\t2\tS1\tA\tG\tREVIEW\tPASS\tPASS\tQC_ALLELE_BALANCE_OUTLIER\t0.8\t.\t.\t.\t.\n"
    )
    with store.connect(database) as db:
        release = db.execute("SELECT id FROM annotation_releases").fetchone()[0]
        store.record_annotation(db, 1, release, gene="GENE1", transcript="TX-STOP",
                                consequence="stop_gained", impact="HIGH")
        newer = store.register_annotation_release(db, "release-2", "VEP", "GRCh38")
        store.record_annotation(db, 1, newer, gene="OTHER", transcript="TX-OTHER", hgvsc="c.-10A>G",
                                consequence="upstream_gene_variant", impact="MODIFIER", canonical=True)
        db.execute(
            "UPDATE calls SET depth=19, reference_depth=16, alternate_depth=3, allele_fraction=NULL, genotype_quality=15 "
            "WHERE variant_id=1 AND analysis_id IN (SELECT id FROM analyses WHERE sample_id=?)", (sample,),
        )
        db.execute(
            "UPDATE calls SET metadata_json=? WHERE variant_id=3 AND analysis_id IN "
            "(SELECT id FROM analyses WHERE sample_id=?)",
            (json.dumps({"format": {"FT": "QC_LOW_DP"}}), sample),
        )
    record = {"run_dir": str(tmp_path)}
    monkeypatch.setattr(api, "_entry", lambda identifier: {"database": database, "record": record})
    monkeypatch.setattr(api, "_entry_database", lambda entry: database)
    page = query.list_variants(database, sample, load_all=True, record=record)
    detail = api.sample_variant_detail("RUN", sample, 1, compact=True)
    asset = Path(__file__).resolve().parents[1] / "src/helper_variants/web/static/variant-browser.js"
    html = tmp_path / "detail.html"
    html.write_text('''<!doctype html><meta charset="utf-8"><body><script type="module">
      import {VariantBrowser} from ASSET;
      const payload=PAYLOAD;
      const assert=(ok,message)=>{if(!ok)throw Error(message);};
      try {
        const viewer=new VariantBrowser(); viewer.activated=true; viewer.selectedRun='RUN';
        viewer.loadLiftover=viewer.loadCarriers=viewer.loadGenePhenotypes=viewer.loadGnomadFrequency=()=>{};
        let carrierBatch;
        viewer.request=async (path, options)=>{
          if(path.includes('/priority-evidence'))return {status:"complete",attempted:5,total:5,outcomes:{FOUND:5}};
          if(path.includes('/variants?'))return structuredClone(payload.page);
          if(path.includes('/variants/1?compact=true'))return structuredClone(payload.detail);
          if(path.endsWith('/carrier-counts')){
            carrierBatch=JSON.parse(options.body).variant_ids;
            return {counts:{1:{same_run:{total:2,heterozygous:1,homozygous:1,other:0},
              historical:{total:5,heterozygous:4,homozygous:1,other:0}}}};
          }
          if(path.endsWith('/carriers'))return {same_run:[],historical:[]};
          if(path.endsWith('/liftover'))return {status:'mapped',target:{reference_build:'GRCh37',chromosome:'1',position:1,reference:'A',alternate:'G'}};
          if(path.endsWith('/gnomad-frequency'))return {availability:'UNAVAILABLE',retrieval_status:'ERROR',message:'Fixture unavailable'};
          if(path.includes('/knowledge/gene-phenotypes/'))return {associations:[],cache:{status:'ready'}};
          throw Error('Unexpected request: '+path);
        };
        document.body.append(viewer);
        const stylesheet=viewer.shadowRoot.querySelector('link');
        if(!stylesheet.sheet)await new Promise((resolve,reject)=>{stylesheet.onload=resolve;stylesheet.onerror=reject;});
        await viewer.openSample({sample_id:1,display_name:'Synthetic sample',variant_count:5},false);
        const workspace=viewer.workspaces.get(viewer.activeWorkspace);
        const newColumns=['acmg_classification','carrier_counts'];
        const originalColumns=viewer.columnOrder.filter(key=>!newColumns.includes(key));
        localStorage.setItem('helper-variant-column-order-v7',JSON.stringify(originalColumns));
        assert(newColumns.every(key=>viewer.loadColumnOrder().includes(key)),'New columns migrate into saved layouts');
        assert(JSON.stringify(viewer.loadColumnOrder().filter(key=>!newColumns.includes(key)))===JSON.stringify(originalColumns),'Migration retains existing column order');
        const tableItem=workspace.items.find(item=>item.variant_id===1);
        await new Promise(resolve=>requestAnimationFrame(resolve));
        const annotationRow=viewer.shadowRoot.querySelector('.table-population-af[data-variant-id="1"]').closest('.variant-row');
        const geneHint=annotationRow.querySelector('.gene-cell .annotation-hint-button');
        const impactHint=annotationRow.querySelector('.annotation-effect-cell .annotation-hint-button');
        const floatingTooltip=viewer.shadowRoot.querySelector('.variant-tooltip');
        assert(geneHint.textContent==='ⓘ' && impactHint.textContent==='▲','Both annotation indicators are rendered');
        for (const hint of [geneHint, impactHint]) {
          const button=hint.getBoundingClientRect();
          const cell=hint.closest('.annotation-cell').getBoundingClientRect();
          assert(button.width>0 && button.left>=cell.left && button.right<=cell.right,
            'The annotation indicator fits inside its table cell');
        }
        geneHint.click();
        assert(!floatingTooltip.hidden && floatingTooltip.textContent.includes('OTHER · TX-OTHER · Canonical · upstream_gene_variant · MODIFIER · gene vicino'),
          'The gene indicator opens a tooltip with the neighboring gene and transcript');
        impactHint.focus({preventScroll:true});
        assert(!floatingTooltip.hidden && floatingTooltip.textContent.includes('GENE1 · TX-STOP · stop_gained · HIGH'),
          'The impact indicator opens its own tooltip on keyboard focus');
        impactHint.dispatchEvent(new KeyboardEvent('keydown',{key:'Escape',bubbles:true}));
        assert(floatingTooltip.hidden && !workspace.detail,'Closing an annotation tooltip leaves the table selected');
        const priorityBadge=viewer.shadowRoot.querySelector('.priority-badge');
        priorityBadge.click();
        const priorityPanel=viewer.shadowRoot.querySelector('.priority-explanation-panel');
        priorityPanel.style.maxHeight='170px';
        const priorityBody=priorityPanel.querySelector('.priority-explanation-scroll');
        const priorityClose=priorityPanel.querySelector('.priority-explanation-close');
        const priorityCloseTop=priorityClose.getBoundingClientRect().top;
        const priorityContentTop=priorityBody.firstElementChild.getBoundingClientRect().top;
        priorityBody.scrollTop=priorityBody.scrollHeight;
        assert(priorityBody.scrollTop>0 && priorityBody.firstElementChild.getBoundingClientRect().top<priorityContentTop
          && priorityClose.getBoundingClientRect().top===priorityCloseTop,'Priority scrolls independently of its header');
        priorityClose.click();
        assert(!viewer.shadowRoot.querySelector('.priority-explanation-panel'),'Priority can be closed while scrolled down');
        const rowAlert=item=>viewer.variantCellNode(workspace,item,'filter_alert').querySelector('.filter-alert');
        const tooltipSource=trigger=>trigger.parentElement.querySelector('[role="tooltip"]');
        const flagged=rowAlert(tableItem);
        const rowTooltip=tooltipSource(flagged);
        const rowHelp=rowTooltip.textContent;
        assert(flagged?.textContent==='▲' && !flagged.hasAttribute('title') &&
          [...rowTooltip.querySelectorAll('strong')].map(heading=>heading.textContent).join('|')==='Filtered variant|Site|Genotype' &&
          rowHelp.includes('QC_LOW_QD · Site quality relative to depth') &&
          rowHelp.includes('QC_LOW_AF · The alternate read fraction is below 25%'),
          'Archived site and genotype flags have explanations in one styled row tooltip');
        const reviewItem=workspace.items.find(item=>item.variant_id===2);
        assert(!rowAlert(reviewItem),'A review-only variant has no filtered warning');
        const sampleItem=workspace.items.find(item=>item.variant_id===3);
        assert(tooltipSource(rowAlert(sampleItem)).textContent.includes('QC_LOW_DP · Sample read depth (DP) is below 20.'),
          'Indexed FORMAT/FT triggers an explanatory row warning');
        assert(!rowAlert(workspace.items.find(item=>item.variant_id===4)),'A passing row has no warning');
        tableItem.acmg_classifications=[{classification:'LIKELY_PATHOGENIC',identity:{disease:'MONDO:1',transcript:'TX.1',inheritance:['AUTOSOMAL_DOMINANT']}}];
        viewer.renderWorkspace();
        await new Promise(resolve=>setTimeout(resolve,0));
        let detailCalls=0;
        const originalLoadDetail=viewer.loadDetail.bind(viewer);
        viewer.loadDetail=(...args)=>{detailCalls++;return originalLoadDetail(...args);};
        const classButton=()=>viewer.shadowRoot.querySelector('.table-acmg-classification[data-variant-id="1"]');
        assert(classButton().textContent==='LP','Table displays only the short HELPER class');
        classButton().click();
        await new Promise(resolve=>setTimeout(resolve,0));
        await new Promise(resolve=>setTimeout(resolve,0));
        assert(detailCalls===1,'Class click does not also trigger the row click');
        let acmg=viewer.shadowRoot.querySelector('.acmg-disclosure');
        assert(acmg.open && viewer.shadowRoot.activeElement===acmg.querySelector('summary'),'Class click opens and focuses ACMG');
        const openedPanel=viewer.shadowRoot.querySelector('.detail-panel');
        acmg.open=false;
        classButton().click();
        assert(acmg.open && viewer.shadowRoot.querySelector('.detail-panel')===openedPanel,'Existing detail opens ACMG without rebuilding');
        await viewer.loadDetail(workspace,1);
        await new Promise(resolve=>setTimeout(resolve,0));
        assert(workspace.detail.annotations.length===4,'Compact detail restores all transcript annotations');
        assert(typeof workspace.detail.annotations[0].release_resources==='object','Release provenance expanded');
        assert(workspace.detail.annotations[0].gene==='OTHER','The first canonical annotation differs from the table gene');
        const detailGene=()=>viewer.shadowRoot.querySelector('.detail-identity-row.original .detail-annotation').textContent;
        const tableGene=()=>viewer.shadowRoot.querySelector('.table-population-af[data-variant-id="1"]').closest('.variant-row')
          .querySelector('.gene-cell .annotation-cell-label').textContent;
        assert(tableGene()==='GENE1' && detailGene()==='GENE1:c.1A>G (p.Lys1Arg)',
          'The detail header uses the table gene and transcript before the first canonical annotation');
        workspace.filters.genes=['OTHER'];
        viewer.updateFilteredVariants(workspace);
        await new Promise(resolve=>requestAnimationFrame(resolve));
        assert(tableGene()==='OTHER' && detailGene()==='OTHER:c.-10A>G',
          'Changing the panel updates the table and the open detail header together');
        workspace.filters.genes=[];
        viewer.updateFilteredVariants(workspace);
        await new Promise(resolve=>requestAnimationFrame(resolve));
        assert(tableGene()==='GENE1' && detailGene()==='GENE1:c.1A>G (p.Lys1Arg)',
          'Clearing the panel restores the primary gene in both views');
        const table=viewer.shadowRoot.querySelector('.variant-viewport');
        const panel=viewer.shadowRoot.querySelector('.detail-panel');
        const panelBody=panel.querySelector('.detail-panel-scroll');
        const detailContent=panel.querySelector('.detail-panel-content');
        const section=title=>[...detailContent.children].find(item=>item.dataset.disclosureKey===title);
        const rowButton=selector=>table.querySelector(`${selector}[data-variant-id="1"]`);
        const population=section('Population frequencies');
        population.open=false;
        const af=rowButton('.table-population-af');
        assert(Number(af.textContent)===tableItem.population_af,'AF_max preserves its table value');
        af.click();
        assert(population.open && population.querySelector('.frequency-direct') &&
          viewer.shadowRoot.activeElement===population.querySelector('summary'),'AF_max opens gnomAD frequencies');
        const carriers=section('Variant carriers');
        carriers.open=false;
        const carrierButton=rowButton('.table-carrier-count');
        const [afBadge, carrierBadge, acmgBadge]=[af,carrierButton,classButton()]
          .map(button=>getComputedStyle(button.firstElementChild));
        assert(['borderRadius','fontSize','fontWeight','padding'].every(
          property=>afBadge[property]===acmgBadge[property] && carrierBadge[property]===acmgBadge[property]
        ) && afBadge.backgroundColor===carrierBadge.backgroundColor && afBadge.textDecorationLine==='none',
          'AF_max and Carriers use the same compact badge styling as ACMG');
        assert(carrierBatch.includes(1) && carrierBatch.length>1 && carrierButton.textContent==='2 (5)',
          'Visible rows load carriers in one batch as current (historical)');
        carrierButton.focus();
        const tips=viewer.shadowRoot.querySelector('.variant-tooltip');
        assert(!tips.hidden && tips.textContent.includes('Current run (other samples): 1 heterozygous, 1 homozygous') &&
          tips.textContent.includes('Historical indexed runs: 4 heterozygous, 1 homozygous'),
          'Carrier counts show zygosity for both groups');
        carrierButton.click();
        assert(carriers.open && viewer.shadowRoot.activeElement===carriers.querySelector('summary'),
          'Carrier counts open and focus the carriers section');
        const detailSection=section('Variant details');
        const field=label=>[...detailSection.querySelectorAll('dt')]
          .find(term=>term.textContent===label)?.nextElementSibling;
        const badge=field('Site filter').querySelector('.detail-filter-status');
        assert(badge.textContent==='FILTER','Site filter collapses site flags into FILTER');
        badge.focus();
        assert(!tips.hidden && tips.textContent.includes('QC_LOW_QD · Site quality relative to depth') &&
          tips.textContent.includes('QC_LOW_BASEQ_RANK_SUM · ALT-supporting bases'),
          'Keyboard focus exposes site filters and their descriptions');
        assert(!tips.textContent.includes('QC_LOW_AF'),'Genotype flags stay separate from site flags');
        const genotypeBadge=field('Genotype filter (FT)').querySelector('.detail-filter-status');
        genotypeBadge.focus();
        assert(genotypeBadge.textContent==='FILTER' && tips.textContent.includes('QC_LOW_AF · The alternate read fraction'),
          'The genotype badge explains its filters');
        const vafLabel='Variant allele fraction (VAF)';
        const rdLabel='Reference reads (RD)', adLabel='Alternate reads (AD)';
        const sampleLabels=[...detailSection.querySelector('.sample-evidence-call > dl').querySelectorAll('dt')]
          .map(label=>label.textContent);
        assert(!sampleLabels.some(label=>label.includes('Base quality')),'Sample evidence omits Base quality');
        assert(sampleLabels.slice(4,8).join('|')===['Total depth (DP)',rdLabel,vafLabel,adLabel].join('|'),
          'VAF replaces ALT in the left column and RD and AD are consecutive in the right column');
        const [rdRect, adRect, vafRect]=[rdLabel,adLabel,vafLabel].map(label=>field(label).getBoundingClientRect());
        assert(rdRect.left===adRect.left && rdRect.top<adRect.top && vafRect.top===adRect.top && vafRect.left<adRect.left,
          'Reference and alternate reads are aligned vertically beside DP and VAF');
        assert(field(vafLabel).textContent.startsWith('15.79%'),'VAF is shown from a read-backed fraction');
        const vafCell=rowButton('.table-population-af').closest('.variant-row').children[viewer.columnOrder.indexOf('allele_fraction')];
        assert(vafCell.textContent==='15.79%' && field(vafLabel).textContent.startsWith(vafCell.textContent),
          'The table displays the same read-backed VAF as Sample evidence');
        assert(field(rdLabel).textContent==='16' && field(adLabel).textContent.startsWith('3'),'Depths are separate');
        for(const [label,code,explanation] of [[vafLabel,'QC_LOW_AF','below 25%'],[adLabel,'QC_LOW_ALT_DEPTH','fewer than 5'],
          ['Total depth (DP)','QC_LOW_DP','below 20'],['Genotype quality (GQ)','QC_LOW_GQ','below 20'],
          ['Base quality rank sum','QC_LOW_BASEQ_RANK_SUM','below the configured cutoff']]){
          const element=field(label), warning=element.querySelector('.metric-warning-icon');
          assert(warning && !warning.hasAttribute('title') && !element.hasAttribute('title'),
            'No native tooltip on the warning or its field for '+label);
          warning.focus();
          assert(!tips.hidden && tips.textContent.includes(code) && tips.textContent.includes(explanation),
            'Styled warning explains '+label);
        }
        assert(viewer.shadowRoot.querySelectorAll('.variant-tooltip').length===1,'Only one floating tooltip');
        const reviewField=viewer.callDetailFields(workspace.detail.calls[0], {review:'QC_ALLELE_BALANCE_OUTLIER'})
          .find(([label])=>label==='QC review')[1];
        assert(reviewField.querySelector('[role="tooltip"]').textContent.includes('above 75%'),
          'The review flag explains the allele-balance threshold');
        assert(!field(rdLabel).querySelector('.metric-warning-icon'),'Unfiltered evidence has no warning icon');
        assert(detailSection.querySelector('.additional-format-heading').textContent==='Additional info','Additional info heading');
        assert(field('Base quality rank sum').textContent.includes('-3.5') && field('RMS mapping quality (MQ)').textContent==='50',
          'Additional info uses quality metrics');
        assert(viewer.qualityFilterBadge('PASS','Site filter').querySelector('.detail-filter-status').textContent==='PASS',
          'An explicit site PASS remains PASS');
        assert(viewer.qualityFilterBadge('.','Site filter').querySelector('.detail-filter-status').textContent==='—',
          'A missing site result stays distinct from PASS');
        const clinvar=section('ClinVar');const transcripts=section('Transcripts');
        clinvar.open=true;transcripts.open=true;section('Variant carriers').open=true;
        section('Variant details').open=false;
        const focused=clinvar.querySelector('summary'); focused.focus();
        panel.style.maxHeight='250px';panel.style.minHeight='0';
        const header=panel.querySelector('.detail-panel-header');
        const close=header.querySelector('.detail-close');
        const hg38=[...header.querySelectorAll('.detail-identity-row')]
          .find(row=>row.querySelector('.detail-build-badge').textContent.includes('GRCh38'));
        const closeTop=close.getBoundingClientRect().top;
        const hg38Top=hg38.getBoundingClientRect().top;
        panelBody.scrollTop=80;
        const scrollTop=panelBody.scrollTop;
        assert(scrollTop>0 && close.getBoundingClientRect().top===closeTop
          && hg38.getBoundingClientRect().top===hg38Top
          && hg38.getBoundingClientRect().bottom<=panelBody.getBoundingClientRect().top,
          'Variant Detail scrolls independently of the close button and GRCh38 coordinates');
        const originalTranscriptCards=viewer.transcriptCards;
        viewer.transcriptCards=()=>{throw Error('A source update cannot rebuild transcript cards');};
        await VariantBrowser.prototype.loadCarriers.call(viewer,workspace,1);
        await VariantBrowser.prototype.loadGenePhenotypes.call(viewer,workspace,1);
        await VariantBrowser.prototype.loadGnomadFrequency.call(viewer,workspace,1);
        await VariantBrowser.prototype.loadLiftover.call(viewer,workspace,1);
        assert(viewer.shadowRoot.querySelector('.variant-viewport')===table,'Table DOM retained across source updates');
        assert(viewer.shadowRoot.querySelector('.detail-panel')===panel,'Detail container retained');
        assert(section('ClinVar')===clinvar && section('Transcripts')===transcripts,'Unchanged sections retain their DOM');
        assert(clinvar.open && transcripts.open && section('Variant carriers').open,'Open sections stay open');
        assert(!section('Variant details').open,'A manually collapsed section stays collapsed');
        assert(viewer.shadowRoot.activeElement===focused,'Focus survives background updates');
        assert(panelBody.scrollTop===scrollTop,'Detail scroll position survives background updates');
        assert(!section('Variant carriers').textContent.includes('Searching indexed runs'),'Only carrier content updates');
        assert(panel.querySelector('.detail-identity').textContent.includes('GRCh37'),'Projected identity updates');
        workspace.detail.classificationsError=null;
        const vusRecords=[0,1,2,3,4,5].map(points=>({
          points,classification:'VUS',identity:{gene:'HGNC:1',disease:`MONDO:${points+10}`,transcript:'TX.1',inheritance:[]}}));
        workspace.detail.classifications=[
          {classification:'BENIGN',identity:{gene:'HGNC:1',disease:'MONDO:1',transcript:'TX.1',inheritance:[]}},
          {classification:'BENIGN',identity:{gene:'HGNC:1',disease:'MONDO:3',transcript:'TX.1',inheritance:[]}},
          ...vusRecords];
        viewer.updateTableClassifications(workspace);
        const vusBadges=[...classButton().querySelectorAll('[data-vus-tier]')];
        assert(classButton().textContent==='VUSVUSVUSB' && vusBadges.map(badge=>badge.dataset.vusTier).join()==='high,mid,low',
          'Each VUS score band and each other class is shown once');
        const vusColors=vusBadges.map(badge=>getComputedStyle(badge).backgroundColor);
        assert(vusColors.join()==='rgb(255, 226, 196),rgb(255, 243, 207),rgb(237, 241, 244)'
          && vusColors[2]===getComputedStyle(af.firstElementChild).backgroundColor,
          'VUS high and mid use orange and yellow, and low matches the neutral AF_max badge');
        const vusHelp=tooltipSource(classButton()).textContent;
        assert(['VUS high · 5 punti','VUS high · 4 punti','VUS mid · 3 punti','VUS mid · 2 punti',
          'VUS low · 1 punto','VUS low · 0 punti'].every(label=>vusHelp.includes(label)),
          'The ACMG tooltip identifies each scored classification in words');
        const gene={hgnc:'HGNC:1',symbol:'GENE1'};
        const associations=vusRecords.map(record=>({gene,association:{disease_id:record.identity.disease}}));
        const contextWorkspace={...workspace,detail:{...workspace.detail,classificationsLoading:false,interpretation_context:{annotations:[{
          transcript:'TX.1',gene_symbol:gene.symbol,contexts:associations.map(({association})=>({
            context:{gene:{identifier:gene.hgnc},disease:{identifier:association.disease_id}}
          }))
        }]}}};
        const vusSummary=viewer.acmgClassificationSummary(contextWorkspace,associations);
        assert([...vusSummary.children].map(badge=>badge.textContent).join()==='VUS high (2),VUS mid (2),VUS low (2)'
          && viewer.classificationButton(contextWorkspace,gene,associations[0].association).dataset.vusTier==='low',
          'Variant Detail applies the same tiers per classification and in the ACMG summary');
        assert(viewer.shadowRoot.querySelector('.variant-viewport')===table,'Updating classification preserves the table');
        assert(viewer.shadowRoot.activeElement===focused && panelBody.scrollTop===scrollTop,'Updating table class retains detail focus and scroll');
        tableItem.acmg_classifications=[];
        assert(viewer.variantCellNode(workspace,tableItem,'acmg_classification').querySelector('button').textContent==='—','Unknown is distinct from VUS');
        viewer.transcriptCards=originalTranscriptCards;
        viewer.toggleVariantSort(workspace,'gene');
        const replacement=viewer.shadowRoot.querySelector('.detail-panel');
        const resizedTranscripts=replacement.querySelector('[data-disclosure-key="Transcripts"]');
        assert(resizedTranscripts.open,'Sorting preserves transcript disclosure');
        replacement.style.width='380px';
        const resizedIdentity=replacement.querySelector('.detail-identity');
        const transcriptBounds=resizedTranscripts.getBoundingClientRect();
        const identityHeight=resizedIdentity.getBoundingClientRect().height;
        replacement.style.width='220px';
        const narrowClose=replacement.querySelector('.detail-close');
        const narrowActions=replacement.querySelector('.detail-heading-actions');
        const clip=replacement.querySelector('.detail-panel-clip');
        const narrowTranscriptBounds=resizedTranscripts.getBoundingClientRect();
        assert(narrowTranscriptBounds.height===transcriptBounds.height
          && narrowTranscriptBounds.width===transcriptBounds.width
          && narrowTranscriptBounds.right>clip.getBoundingClientRect().right
          && getComputedStyle(clip).overflowX==='clip'
          && resizedIdentity.getBoundingClientRect().height===identityHeight,
          'Narrowing clips the fields to the right at their original height');
        assert(narrowClose.getBoundingClientRect().right<=replacement.getBoundingClientRect().right
          && narrowActions.scrollWidth>narrowActions.clientWidth && getComputedStyle(narrowActions).overflowX==='clip',
          'Close stays accessible when the detail panel is resized narrower');
        narrowClose.click();
        assert(!viewer.shadowRoot.querySelector('.detail-panel'),'Variant Detail can be closed after scrolling');
        await new Promise(resolve=>requestAnimationFrame(resolve));
        viewer.shadowRoot.querySelector('.table-population-af[data-variant-id="1"]').click();
        await new Promise(resolve=>setTimeout(resolve,0));
        const newPanel=viewer.shadowRoot.querySelector('.detail-panel');
        const newPopulation=newPanel.querySelector('[data-disclosure-key="Population frequencies"]');
        assert(newPopulation.open && newPopulation.querySelector('.frequency-direct'),'AF_max also opens a closed detail panel directly to gnomAD');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
    </script>'''.replace('ASSET', json.dumps(asset.as_uri())).replace('PAYLOAD', json.dumps(dict(page=page, detail=detail))))
    result = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu',
        '--disable-background-networking', '--disable-dev-shm-usage', '--no-first-run',
        '--window-size=1280,900',
        '--run-all-compositor-stages-before-draw', '--disable-renderer-backgrounding',
        '--disable-background-timer-throttling',
        '--allow-file-access-from-files', '--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome"}', '--virtual-time-budget=5000', '--dump-dom', html.as_uri()],
        capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-6000:]


def test_acmg_navigation_reuses_results_and_inflight_requests_in_browser(tmp_path, monkeypatch):
    chrome = shutil.which("google-chrome")
    if chrome is None:
        pytest.skip("Chrome unavailable")
    database, sample, _ = query_store(tmp_path)
    install(tmp_path, monkeypatch, [at(1)])
    monkeypatch.setattr(api, "_entry", lambda identifier: {"database": database})
    monkeypatch.setattr(api, "_entry_database", lambda entry: database)
    page = query.list_variants(database, sample, load_all=True)
    details = {variant: api.sample_variant_detail("RUN", sample, variant, compact=True) for variant in (1, 2)}
    asset = Path(__file__).resolve().parents[1] / "src/helper_variants/web/static/variant-browser.js"
    html = tmp_path / "acmg-loading.html"
    html.write_text('''<!doctype html><meta charset="utf-8"><body><script type="module">
      import {VariantBrowser} from ASSET;
      const payload=PAYLOAD;
      const assert=(ok,message)=>{if(!ok)throw Error(message);};
      try {
        const viewer=new VariantBrowser(); viewer.activated=true; viewer.selectedRun='RUN';
        viewer.loadLiftover=viewer.loadCarriers=viewer.loadGnomadFrequency=()=>{};
        let evaluations=0, detailReads=0, release;
        const delayed=new Promise(resolve=>{release=resolve;});
        window.fetch=async(path,options)=>{
          assert(path==='/api/acmg-calculator/classification/automatic','Only the automatic endpoint is requested');
          const id=JSON.parse(options.body).variant_id; evaluations++;
          if(evaluations===1)await delayed;
          assert(!options.signal.aborted,'Changing variants must not abort shared ACMG work');
          return {ok:true,json:async()=>({items:[],automatic:[],mains:[],context_ready:true})};
        };
        viewer.request=async path=>{
          if(path.includes('/priority-evidence'))return {status:'complete',attempted:5,total:5,outcomes:{FOUND:5}};
          if(path.includes('/variants?'))return structuredClone(payload.page);
          const id=path.match(/\\/variants\\/(\\d+)\\?compact=true/);
          if(id){detailReads++;return structuredClone(payload.details[id[1]]);}
          if(path.includes('/knowledge/gene-phenotypes/'))return {associations:[],cache:{status:'ready'}};
          throw Error('Unexpected request: '+path);
        };
        document.body.append(viewer);
        const sheet=viewer.shadowRoot.querySelector('link');
        if(!sheet.sheet)await new Promise((resolve,reject)=>{sheet.onload=resolve;sheet.onerror=reject;});
        await viewer.openSample({sample_id:1,display_name:'Synthetic sample',variant_count:5},false);
        const workspace=viewer.workspaces.get(viewer.activeWorkspace);
        await viewer.loadDetail(workspace,1);
        assert(evaluations===1,'First variant starts exactly one request');
        await viewer.loadDetail(workspace,2);
        await viewer.loadClassifications(workspace,2);
        await viewer.loadDetail(workspace,1);
        const repeated=viewer.loadClassifications(workspace,1);
        assert(evaluations===2,'Returning during an in-flight request shares it');
        release();await repeated;
        const reads=detailReads;
        await viewer.loadDetail(workspace,1);
        await viewer.loadDetail(workspace,1,{section:'ACMG'});
        assert(detailReads===reads && evaluations===2,'Reclicking a loaded variant retains the detail and ACMG');
        viewer.toggleVariantSort(workspace,'gene');
        await viewer.loadGenePhenotypes(workspace,1);
        await viewer.loadClassifications(workspace,1);
        assert(evaluations===2,'Sorting and source-section refreshes reuse ACMG results');
        workspace.detail.metadata={...workspace.detail.metadata,gnomad_enrichment:{retrieved_at:'updated'}};
        await viewer.loadClassifications(workspace,1);
        assert(evaluations===2,'Population cache metadata does not invalidate ACMG');
        workspace.detail.gnomadFrequency={release:'synthetic',availability:'AVAILABLE',datasets:{joint:{af:0.001}}};
        await viewer.loadClassifications(workspace,1);
        assert(evaluations===3,'Changed population facts refresh automatic classification');
        workspace.detail.gnomadFrequency.retrieved_at='later';
        await viewer.loadClassifications(workspace,1);
        assert(evaluations===3,'Retrieval timestamps preserve automatic results');
        const freshFrequency=structuredClone(workspace.detail.gnomadFrequency);
        const identity={gene:'HGNC:1',disease:'MONDO:1',transcript:'TX.1',inheritance:[]};
        workspace.detail.classifications=[{identity,classification:'BENIGN'}];viewer.updateTableClassifications(workspace);
        await viewer.loadDetail(workspace,2);await viewer.loadClassifications(workspace,2);
        payload.details['1'].detail.gnomad_frequency=freshFrequency;
        await viewer.loadDetail(workspace,1);await viewer.loadClassifications(workspace,1);
        assert(evaluations===3 && workspace.detail.classifications[0].classification==='BENIGN','Navigation retains manual saves without extra requests');
        workspace.detail.acmg_revision='changed biological source';
        await viewer.loadClassifications(workspace,1);
        assert(evaluations===4,'A genuine input revision permits one new request');
        document.body.dataset.result='PASS';
      }catch(error){document.body.dataset.result='FAIL';document.body.append(String(error.stack));}
    </script>'''.replace('ASSET', json.dumps(asset.as_uri())).replace('PAYLOAD', json.dumps(dict(page=page, details=details))))
    result = subprocess.run([chrome, '--headless=new', '--no-sandbox', '--disable-gpu',
        '--disable-background-networking', '--disable-dev-shm-usage', '--no-first-run',
        '--run-all-compositor-stages-before-draw', '--disable-renderer-backgrounding', '--disable-background-timer-throttling',
        '--allow-file-access-from-files', '--host-resolver-rules=MAP * ~NOTFOUND',
        f'--user-data-dir={tmp_path / "chrome"}', '--virtual-time-budget=5000', '--dump-dom', html.as_uri()],
        capture_output=True, text=True, timeout=45)
    assert result.returncode == 0, result.stderr[-1500:]
    assert 'data-result="PASS"' in result.stdout, result.stdout[-6000:]
