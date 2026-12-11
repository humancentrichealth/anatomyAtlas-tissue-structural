# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Graph and native vaults for the six locally calibrated structural specimens."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import author as a
from specimens import SCALE

OCC='tissue-occupied-dissection-interface'
Q='https://schema.qualiadb.org/anatomy#'
BIO=Path('C:/github/ontology/biomedical')
UB='http://purl.obolibrary.org/obo/UBERON_'
FMA='http://purl.org/sig/ont/fma/fma'
HEADER=f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
@prefix a: <{a.NS}> .
@prefix q: <{Q}> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
"""
REFERENCES={
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4831337/':'Synchrotron human cortical canal morphology.',
 'https://journals.plos.org/plosone/article?id=10.1371%2Fjournal.pone.0168173':'Human iliac-crest marrow vessel immunohistology.',
 'https://www.oarsijournal.com/article/S1063-4584%2806%2900047-1/fulltext':'Primary in-situ chondron confocal morphology and depth variation.',
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4748973/':'Cryo-electron tomography of native triadic T-tubule and terminal cisternae.',
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC8054911/':'Cryo-tomographic architecture of sarcomeric bands and myofilaments.',
 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4628572/':'Human histomorphometry of four ordered fibrocartilaginous insertion zones.',
 'https://onlinelibrary.wiley.com/doi/10.1111/joa.12837':'Three-dimensional primary study of the murine Achilles tendon insertion; source of structural morphology.'}
MAPPINGS={
 'transverse-volkmann-canal':('FMA','224789','canal of volkmann'),
 'longitudinal-haversian-canal':('FMA','224787','haversian canal'),
 'haversian-canal-space':('FMA','242875','space of haversian canal'),
 'volkmann-canal-space':('FMA','242877','space of canal of volkmann'),
 'cortical-osteon-frame':('UBERON','0014730','osteon'),
 'cortical-osteonal-matrix':('UBERON','0001439','compact bone tissue'),
 'hematopoietic-marrow-and-stroma':('UBERON','0002371','bone marrow'),
 'hyaline-cartilage-matrix':('UBERON','4000108','non-mineralized hyaline cartilage tissue'),
 'sarcomere-z-disc-reference':('UBERON','0001134','skeletal muscle tissue'),
 'tensile-tendon':('UBERON','0000043','tendon'),
 'four-zone-fibrocartilaginous-enthesis':('UBERON','0035845','enthesis'),
 'unmineralized-fibrocartilage':('UBERON','0001995','fibrocartilage'),
 'mineralized-fibrocartilage':('UBERON','0001995','fibrocartilage')}
lit=lambda value:json.dumps(value,ensure_ascii=False)
r=lambda suffix:f'<{a.IRI}#{suffix}>'
ROOT=f'<{a.IRI}>'

def write(path,data):
    if path.exists():
        assert path.read_text(encoding='utf8')==data
    else:
        with path.open('x',encoding='utf8',newline='\n') as f:f.write(data)

def ask(folder,vault,query,name):
    log=folder/(name+'.log')
    raw=log.read_text(encoding='utf8') if log.exists() else a.native(folder,
        ['sparql','--vault',a.long_path(vault),'--query',query,'--format','json','--limit',256],log.name)
    return json.JSONDecoder().raw_decode(raw.lstrip())[0]['bindings']

def prior():
    root=Path('C:/github/anatomy')
    ledger=root/'working/medical-atlas/production-wave-81/active-release.json'
    row=next(x for x in json.loads(ledger.read_bytes())['jobs'] if x['job']==a.JOB)
    for claim in [*row['files'].values(),*row['reviews']]:
        assert a.pin(root/claim['path'])['sha256']==claim['sha256']
    return {'role':'verified-regional-detail-component',
            **{k:row[k] for k in ('assetId','memberKey','scope','openScope','files','reviews')}}

def build(folder,whole,charts,registered,review,scope,regional):
    rows=[f'{ROOT} a a:StructuralTissueMicroAtlas ; dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> ; a:sourceSha256 "{whole["sha256"]}" ; dct:description {lit(scope)} .']
    for uri,label in REFERENCES.items():
        rows.append(f'{ROOT} dct:source <{uri}> . <{uri}> rdfs:label {lit(label)} .')
    for key,chart in charts.items():
        subj=r(key)
        rows.append(f'{ROOT} a:hasNativeChart {subj} . {subj} a a:RegisteredNativeDisplay ; a:hmcMemberKey {lit(chart["member"])} ; a:sourceSha256 {lit(chart["sha256"])} .')
    rows.append(f'{ROOT} a:recommendedInteriorDisplay {r("complete-tissue-atlas")} .')
    chart_graph={'osteon':'cortical-osteon','trabecular-arch':'cancellous-trabecular-marrow',
                 'chondron':'hyaline-chondron','sarcomere':'sarcomere','triad':'triad','enthesis':'four-zone-enthesis'}
    for label,cal in SCALE.items():
        subj=r(chart_graph[label]); origin=cal['originM']
        rows.append(f'{subj} a:displayMetreToBiologicalMicrometres {float(cal["micrometresPerDisplayMetre"])} ; a:displayOriginX {float(origin[0])} ; a:displayOriginY {float(origin[1])} ; a:displayOriginZ {float(origin[2])} .')
    for target,obs in review.items():
        rows.append(f'{ROOT} a:namedTarget <{target}> . <{target}> a:qualifiedSectionTriangles {obs["genuineLumenTriangles"]} ; a:scoredSourceSha256 "{obs["sourceSha256"]}" ; a:hmcMemberKey {lit(obs["member"])} .')
        if obs['mode']=='occupied-interface':
            rows.append(f'<{target}> q:compartmentOccupancy "{OCC}" ; a:intactPrimarySha256 "{obs["intactPrimarySha256"]}" ; a:intactTissueSourceSha256 "{obs["intactTissueSourceSha256"]}" ; a:anatomicalDMin {obs["radialDepth"][0]} ; a:anatomicalDMax {obs["radialDepth"][1]} ; a:qualifiedIntactTissueTriangles {obs["qualifiedIntactTissueTriangles"]} .')
    for name,obs in registered.items():
        subj=r(name)
        rows.append(f'{ROOT} a:hasRegisteredSection {subj} . {subj} a:hmcMemberKey {lit(obs["nativeMember"])} ; a:sourceSha256 {lit(obs["sourceLeaf"]["sha256"])} ; a:signedFieldSha256 {lit(obs["sourceField"]["sha256"])} ; a:sourcePlaneABCD {lit(" ".join(map(str,obs["planeABCD"])))} .')
    triad=r(a.TARGETS['triad'])
    rows.extend([f'{r("triad")} a:containsCompartment {r("transverse-tubule-lumen")}, {r("first-terminal-cisterna-lumen")}, {r("second-terminal-cisterna-lumen")} .',
      f'{triad} a:scoredCompartment {r("first-terminal-cisterna-lumen")} .',
      f'{r("transverse-tubule-lumen")} a:connectsTo {r("extracellular-sarcolemmal-space")} ; a:separatedByMembraneFrom {r("first-terminal-cisterna-lumen")}, {r("second-terminal-cisterna-lumen")} .',
      f'{r("triad")} a:registeredAINormalizedToSarcomere {r("sarcomere")} ; a:displayOffsetY 0.057 .',
      f'{r("hyaline-chondron")} a:containsTissue {r("chondrocyte")}, {r("pericellular-matrix")}, {r("hyaline-cartilage-matrix")} .',
      f'{r("trabecular-arch-intact-marrow-tissue")} a:containsCompartment {r("marrow-sinusoidal-blood-lumen")} .',
      f'{r("longitudinal-haversian-canal")} a:connectsTo {r("transverse-volkmann-canal")} .',
      f'{r("four-zone-enthesis")} a:hasZone {r("tensile-tendon")}, {r("unmineralized-fibrocartilage")}, {r("mineralized-fibrocartilage")}, {r("subentheseal-bone")} ; a:tidemarkDisplayY -0.228 .'])
    for i,name in enumerate(['tensile-tendon','unmineralized-fibrocartilage','mineralized-fibrocartilage','subentheseal-bone'],1):
        rows.append(f'{r(name)} a:enthesisZoneOrder {i} .')
    old=f'<{regional["assetId"]}>'
    rows.append(f'{ROOT} a:hasVerifiedRegionalDetail {old} . {old} a:hmcMemberKey {lit(regional["memberKey"])} .')
    for k,v in regional['files'].items():rows.append(f'{old} a:{k}Sha256 {lit(v["sha256"])} .')
    def mapping(key,pin):
        ontology,code,label=pin
        uri=(FMA if ontology=='FMA' else UB)+code
        vault=BIO/('FMA/fma.q42' if ontology=='FMA' else 'uberon/uberon.q42')
        if key in ('sarcomere-z-disc-reference','hyaline-cartilage-matrix'):
            relation='a:associatedTissueContext'
        elif key in ('unmineralized-fibrocartilage','mineralized-fibrocartilage'):
            relation='skos:broadMatch'
        else:
            relation='skos:exactMatch'
        statement=f'{r(key)} {relation} <{uri}> .'
        actual=ask(folder,vault,f'SELECT ?label WHERE {{ <{uri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}',key+'-ontology')
        assert any(label==item['?label'].lower().split('@')[0].strip('"') for item in actual),(key,actual)
        return statement,{'nativeVault':str(vault),'iri':uri,'label':label,'relation':relation,'labels':actual}
    with ThreadPoolExecutor(max_workers=5) as pool:
        ent=list(pool.map(lambda pair:mapping(*pair),MAPPINGS.items()))
    rows.extend(p[0] for p in ent)
    graph=HEADER+'\n'.join(rows)+'\n'
    shape=HEADER+f'''@prefix sh: <http://www.w3.org/ns/shacl#> .
a:StructuralTissueShape a sh:NodeShape ; sh:targetNode {ROOT} ;
  sh:property [ sh:path a:namedTarget ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI ] ;
  sh:property [ sh:path a:hasNativeChart ; sh:minCount 6 ; sh:nodeKind sh:IRI ] .
'''
    write(folder/'element.n3',graph)
    write(folder/'element.shacl.ttl',shape)
    write(folder/'element.shex',HEADER+'<StructuralTissueShape> { a:namedTarget IRI{3} ; a:hasNativeChart IRI+ }\n')
    write(folder/'element.rules.n3',HEADER+'{ ?cell a:partOf ?tissue . ?tissue a:partOf ?specimen . } => { ?cell a:registeredPartOf ?specimen . } .\n')
    write(folder/'authorship.n3',HEADER+f'{ROOT} dct:creator "Timothy Charles Holborn" ; dct:license <{a.LICENSE_IRI}> .\n')
    strata=['Native signed structural tissue charts','Synthetic sarcomere and insertion guides','Specimen interface occupancy',
            'Molecular morphology contextual source','Cellular lacunae and muscle ultrastructure','Independent microscope chart registration','L6QuantumPhysics']
    manifest=[f'# {a.COPYRIGHT}',f'# {a.LICENSE} {a.LICENSE_IRI}','schema: yaml-ld-q42/v2','id: '+lit(a.IRI),'strata:']
    manifest.extend(f'  {("L"+str(i)) if i<6 else "L6QuantumPhysics"}: {lit(value)}' for i,value in enumerate(strata))
    write(folder/'manifest.q42.yaml','\n'.join(manifest)+'\n')
    vaults={}
    for stem in ('element',a.SLUG):
        vault=folder/(stem+'.q42')
        if not a.long_path(vault).exists():a.native(folder,['compile','--source',folder/'element.n3','--out',a.long_path(vault),'--format','n3'],('structure' if stem!= 'element' else stem)+'-compile.log')
        prefix='structure' if stem!='element' else stem
        found=ask(folder,vault,f'SELECT ?t ?n WHERE {{ {ROOT} <{a.NS}namedTarget> ?t . ?t <{a.NS}qualifiedSectionTriangles> ?n }}',prefix+'-counts')
        occ=ask(folder,vault,f'SELECT ?t ?o WHERE {{ {ROOT} <{a.NS}namedTarget> ?t . ?t <{Q}compartmentOccupancy> ?o }}',prefix+'-occupancy')
        context=ask(folder,vault,f'SELECT ?s ?t WHERE {{ ?s <{a.NS}associatedTissueContext> ?t }}',prefix+'-tissue-context')
        assert len(found)==3 and len(occ)==1 and occ[0]['?o']==OCC
        assert len(context)==2
        vaults[prefix]={'vault':a.pin(vault),'qualifiedTargets':found,'occupiedInterface':occ,'associatedTissueContexts':context}
    report=folder/'native-semantic-replay.json'
    if not report.exists():a.save(report,{'nativeVaults':vaults,'nativeReferenceMappings':[m for _,m in ent]})
    return graph,shape
