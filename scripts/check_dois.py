"""Check reference DOIs against the public Crossref API (metadata only)."""
import requests, json
dois = {
 'Ballantyne 2002': '10.1016/S0277-3791(02)00005-7', 'Baraer 2012': '10.3189/2012JoG11J186', 'Bathurst 1985': '10.1061/(ASCE)0733-9429(1985)111:4(625)',
 'Buffington Montgomery 1997': '10.1029/96WR03190', 'Buffington Montgomery 1999': '10.1029/1999WR900232', 'Carrivick Heckmann 2017': '10.1016/j.geomorph.2017.01.037',
 'Church 2006': '10.1146/annurev.earth.33.092203.122721', 'Dietrich 1989': '10.1038/340215a0', 'Drusch 2012': '10.1016/j.rse.2011.11.026', 'Ferguson 2007': '10.1029/2006WR005422',
 'Ferguson Church 2004': '10.1306/051204740933', 'Guittard 2017': '10.1007/s10661-017-6353-0', 'Harrigan 2020': '10.5194/essd-12-2043-2020', 'Herman Usher 2017': '10.21105/joss.00097',
 'Lamb 2008': '10.1029/2007JF000831', 'McFeeters 1996': '10.1080/01431169608948714', 'Morera 2013': '10.5194/hess-17-4641-2013', 'Morera 2017': '10.1038/s41598-017-12220-x',
 'Nitsche 2011': '10.1029/2011WR010645', 'Parker Klingeman 1982': '10.1029/WR018i005p01409', 'Pfeiffer 2017': '10.1073/pnas.1612907114', 'Phillips Jerolmack 2016': '10.1126/science.aad3348',
 'Recking 2013': '10.1061/(ASCE)HY.1943-7900.0000653', 'Rickenmann 2001': '10.1029/2001WR000319', 'Rickenmann Recking 2011': '10.1029/2010WR009793', 'Saltelli 2010': '10.1016/j.cpc.2009.09.018',
 'Sobol 2001': '10.1016/S0378-4754(00)00270-6', 'Turowski 2010': '10.1111/j.1365-3091.2009.01140.x', 'Vuille 2018': '10.1016/j.earscirev.2017.09.019',
 'Wilcock Crowe 2003': '10.1061/(ASCE)0733-9429(2003)129:2(120)', 'Wong Parker 2006': '10.1061/(ASCE)0733-9429(2006)132:11(1159)', 'Xu 2006': '10.1080/01431160600589179'}
H = {'User-Agent': 'doi-check-script'}
out = {}
for k, d in dois.items():
    try:
        r = requests.get('https://api.crossref.org/works/' + requests.utils.quote(d, safe=''), timeout=20, headers=H)
        if r.status_code == 200:
            m = r.json()['message']
            out[k] = dict(doi=d, ok=True, title=m.get('title', [''])[0][:90], year=m.get('issued', {}).get('date-parts', [[None]])[0][0],
                          journal=(m.get('container-title') or [''])[0][:40], vol=m.get('volume'), page=m.get('page') or m.get('article-number'))
        else:
            out[k] = dict(doi=d, ok=False, status=r.status_code)
    except Exception as e:
        out[k] = dict(doi=d, ok=False, err=str(e)[:80])
    o = out[k]; print(k, o.get('ok'), o.get('year'), o.get('journal'), o.get('vol'), o.get('page'), '|', o.get('title', o.get('status', o.get('err'))))
for q in ('Trace metal stream contamination in a post peak water context Cordillera Blanca Guittard',
          'Diaz-Salas Guevara Rosales coeficiente de rugosidad de Manning granulometria rio Santa'):
    r = requests.get('https://api.crossref.org/works', params={'query.bibliographic': q, 'rows': 2}, timeout=20, headers=H)
    for it in r.json()['message']['items']:
        print('SEARCH', it['DOI'], it.get('title'), it.get('container-title'), it.get('volume'), it.get('page'), it.get('issued'))
json.dump(out, open('results/res_doi_check.json', 'w'), indent=1)
