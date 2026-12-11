import sys, csv, xml.etree.ElementTree as ET
keep=['Codigo','Nome','nmEstado','RioNome','Latitude','Longitude','ResponsavelSigla','OperadoraSigla','TipoEstacao','TipoEstacaoQualAgua','TipoEstacaoDescLiquida','TipoEstacaoTelemetrica','PeriodoQualAguaInicio','PeriodoQualAguaFim','PeriodoEscalaInicio','PeriodoEscalaFim','TipoRedeQualAgua','Operando','UltimaAtualizacao']
rows=[]
for ev,el in ET.iterparse(sys.argv[1]):
    if el.tag=='Table':
        rows.append([ (el.findtext(k) or '').strip() for k in keep]); el.clear()
w=csv.writer(open(sys.argv[2],'w',newline='')); w.writerow(keep); w.writerows(rows); print(len(rows))
