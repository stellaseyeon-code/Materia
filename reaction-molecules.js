window.MateriaMolecules=(()=>{
const A=(id,e,x,y,z=0,q='')=>({id,e,p:[x,y,z],q});
const B=(a,b,n=1)=>({a,b,n});
const G=(atoms,bonds)=>({atoms,bonds});
const clone=x=>JSON.parse(JSON.stringify(x));
const edit=(g,fn)=>{let h=clone(g);fn(h);return h};
const atom=(g,id)=>g.atoms.find(a=>a.id===id);
const removeBond=(g,a,b)=>g.bonds=g.bonds.filter(x=>!(x.a===a&&x.b===b||x.a===b&&x.b===a));
const add=(g,a,b,n=1)=>g.bonds.push(B(a,b,n));
const move=(g,id,p)=>atom(g,id).p=p;
const charge=(g,id,q)=>atom(g,id).q=q;
const bondOrder=(g,a,b,n)=>{removeBond(g,a,b);add(g,a,b,n)};
const attach=(g,a,b)=>{g.atoms.push(a);add(g,a.id,b)};
const detach=(g,id)=>{g.atoms=g.atoms.filter(a=>a.id!==id);g.bonds=g.bonds.filter(b=>b.a!==id&&b.b!==id)};
const methyl=(g,id,center,dir)=>{const p=atom(g,id).p;const v=dir||[0,1,0];const norm=Math.hypot(...v);const u=v.map(x=>x/norm);const ref=Math.abs(u[2])<.8?[0,0,1]:[0,1,0];let w=[u[1]*ref[2]-u[2]*ref[1],u[2]*ref[0]-u[0]*ref[2],u[0]*ref[1]-u[1]*ref[0]];let l=Math.hypot(...w);w=w.map(x=>x/l);const t=[u[1]*w[2]-u[2]*w[1],u[2]*w[0]-u[0]*w[2],u[0]*w[1]-u[1]*w[0]];for(let i=0;i<3;i++){let theta=i*2*Math.PI/3;attach(g,A(id+'h'+i,'H',...p.map((x,j)=>x+.36*u[j]+1.02*(Math.cos(theta)*w[j]+Math.sin(theta)*t[j]))),id)}};
const R={};
R['Br•']=G([A('rbr','Br',0,0,0,'•')],[]);
R.HBr=G([A('rh','H',-.7,0),A('rbr','Br',.7,0)],[B('rh','rbr')]);
R['Br₂']=G([A('rbr','Br',-1.1,0),A('rbr2','Br',1.1,0)],[B('rbr','rbr2')]);
R['CN⁻']=G([A('rc','C',-.6,0,0,'−'),A('rn','N',.6,0)],[B('rc','rn',3)]);
R['I⁻']=G([A('ri','I',0,0,0,'−')],[]);
R['H⁻ (NaH)']=G([A('rh','H',-.7,0,0,'−'),A('rna','Na',.8,0,0,'+')],[]);
R['OH⁻']=G([A('ro','O',-.4,0,0,'−'),A('rh','H',.5,.3)],[B('ro','rh')]);
R['CH₃O⁻']=G([A('rc','C',-.75,0),A('ro','O',.65,0,0,'−')],[B('rc','ro')]);methyl(R['CH₃O⁻'],'rc','ro',[-1,0,0]);
R['CH₃OH']=edit(R['CH₃O⁻'],g=>{charge(g,'ro','');attach(g,A('rh','H',1.05,.85),'ro')});
R['EtO⁻']=G([A('ro','O',1.4,0,0,'−'),A('rc','C',0,0),A('rc2','C',-1.1,.9),A('rha','H',-.2,-.7,.8),A('rhb','H',-.2,-.7,-.8)],[B('ro','rc'),B('rc','rc2'),B('rc','rha'),B('rc','rhb')]);methyl(R['EtO⁻'],'rc2','rc',[-1,1,0]);
R['EtOH']=edit(R['EtO⁻'],g=>{charge(g,'ro','');attach(g,A('rh','H',1.8,.8),'ro')});
R['H₃O⁺']=G([A('ro','O',0,0,0,'+'),A('rh','H',.95,0),A('rh2','H',-.4,.8),A('rh3','H',-.4,-.5,.7)],[B('ro','rh'),B('ro','rh2'),B('ro','rh3')]);
R['H₂O']=G([A('ro','O',0,0),A('rh','H',.76,.58),A('rh2','H',-.76,.58)],[B('ro','rh'),B('ro','rh2')]);
R['H⁺ (acid transfer)']=R['H₃O⁺'];
R['NaNH₂']=G([A('rn','N',0,0,0,'−'),A('rh','H',-.8,.6),A('rh2','H',.8,.6),A('rna','Na',0,-1.7,0,'+')],[B('rn','rh'),B('rn','rh2')]);
R['CH₃Br']=G([A('rc','C',0,0),A('rbr','Br',1.9,0)],[B('rc','rbr')]);methyl(R['CH₃Br'],'rc','rbr',[-1,0,0]);
const cases=[];
const step=(reagent,env,label,why,graph)=>({reagent,env,label,why,graph});
const mission=(ch,title,source,start,graph,steps,choices)=>cases.push({ch,title,source,start,graph,steps,choices});
function alkene(){let g=G([A('c1','C',-.67,0),A('c2','C',.67,0),A('m1','C',1.42,1.3),A('m2','C',1.42,-1.3),A('h1','H',-1.2,.94),A('h2','H',-1.2,-.94)],[B('c1','c2',2),B('c2','m1'),B('c2','m2'),B('c1','h1'),B('c1','h2')]);methyl(g,'m1','c2',[.75,1.3,0]);methyl(g,'m2','c2',[.75,-1.3,0]);return g}
let g=alkene(),g1=edit(g,h=>{bondOrder(h,'c1','c2',1);attach(h,A('br','Br',-1.15,0,1.8),'c1');move(h,'h1',[-1.2,.92,-.45]);move(h,'h2',[-1.2,-.92,-.45]);charge(h,'c2','•')}),g2=edit(g1,h=>{charge(h,'c2','');attach(h,A('h3','H',1.1,0,-1),'c2');move(h,'m1',[1.4,1.15,.5]);move(h,'m2',[1.4,-1.15,.5]);for(const [id,dy] of [['m1',1],['m2',-1]])for(let i=0;i<3;i++){let a=atom(h,id+'h'+i);a.p[1]-=.15*dy;a.p[2]+=.5}});
mission(10,'Radical addition','Chapter 10 Part 1 · PDF pp.6, 8','2-methylpropene',g,[step('Br•','Peroxide / radical conditions','Tertiary carbon radical','Br adds to the terminal carbon; the π bond is consumed and the radical resides at the tertiary carbon.',g1),step('HBr','Peroxide / radical conditions','1-bromo-2-methylpropane','The radical abstracts H from HBr. Br• is regenerated (not incorporated a second time).',g2)],['Br•','HBr','Br₂','OH⁻']);
let s=G([A('c','C',0,0),A('br','Br',1.9,0),A('me','C',-.5,1.42),A('r','C',-.5,-.71,1.23),A('h','H',-.36,-.5,-.87),A('r2','C',-1.8,-.9,1.6),A('r3','C',-2.6,.15,2.1),A('r4','C',-3.9,-.05,2.5),A('r5','C',-4.7,1,3),A('r6','C',-6,.8,3.4)],[B('c','br'),B('c','me'),B('c','r'),B('c','h'),B('r','r2'),B('r2','r3'),B('r3','r4'),B('r4','r5'),B('r5','r6')]);methyl(s,'me','c',[-.5,1.42,0]);methyl(s,'r6','r5',[-1.3,-.2,.4]);for(let i=0;i<5;i++){let id=i===0?'r':'r'+(i+1),p=atom(s,id).p;attach(s,A(id+'ha','H',p[0],p[1]-.65,p[2]+.8),id);attach(s,A(id+'hb','H',p[0],p[1]+.65,p[2]-.8),id)}
let s1=edit(s,h=>{removeBond(h,'c','br');move(h,'br',[3.6,0,0]);charge(h,'br','−');attach(h,A('ns','S',-1.82,0,0),'c');attach(h,A('ec','C',-2.6,1.45,0),'ns');attach(h,A('ec2','C',-3.9,1.4,.7),'ec');attach(h,A('eha','H',-2.7,1.8,-1),'ec');attach(h,A('ehb','H',-2,2.2,.5),'ec');methyl(h,'ec2','ec',[-1.3,0,.7]);for(const id of ['me','meh0','meh1','meh2','r','r2','r3','r4','r5','r6','h','rha','rhb','r2ha','r2hb','r3ha','r3hb','r4ha','r4hb','r5ha','r5hb','r6h0','r6h1','r6h2'])atom(h,id).p[0]*=-1});
R['EtS⁻']=edit(R['EtO⁻'],h=>{atom(h,'ro').e='S'});
mission(9,'Backside substitution','Chapter 9 · slide 14, PDF p.16','2-bromooctane (one configured stereoisomer)',s,[step('EtS⁻','EtOH · lecture conditions','2-(ethylthio)octane + Br⁻','Sulfur attacks from the opposite side of the leaving group. The three other substituents invert together; SN2 is concerted, not a carbocation pathway.',s1)],['EtS⁻','CN⁻','HBr','OH⁻']);
let a=G([A('c0','C',-1.4,0),A('c1','C',0,0),A('c2','C',.7,1.3),A('c3','C',2.2,1.3),A('o','O',.65,-1.2),A('oh','H',1.4,-1.7),A('hc','H',.2,0,1.08)],[B('c0','c1'),B('c1','c2'),B('c2','c3'),B('c1','o'),B('o','oh'),B('c1','hc')]);methyl(a,'c0','c1',[-1,0,0]);methyl(a,'c3','c2',[1,0,0]);attach(a,A('h2a','H',.4,1.9,.85),'c2');attach(a,A('h2b','H',.4,1.9,-.85),'c2');let a1=edit(a,h=>{removeBond(h,'o','oh');charge(h,'o','−');move(h,'oh',[3.2,-1.4,0]);attach(h,A('hyd','H',3.94,-1.4,0),'oh')});
mission(11,'Alcohol deprotonation','Chapter 11 · slide 03, PDF p.5','2-butanol',a,[step('H⁻ (NaH)','Anhydrous strong-base conditions','2-butoxide + H₂','Hydride abstracts the O–H proton. The oxygen retains the bond electrons and H₂ forms. Sodium is a spectator counterion.',a1)],['H⁻ (NaH)','OH⁻','H₃O⁺','Br₂']);
function epoxide(){let h=G([A('ca','C',-.74,0),A('cb','C',.74,0),A('o','O',0,1.22),A('ma','C',-1.5,-.68,.95),A('mb','C',-1.5,-.68,-.95),A('ha','H',1.35,-.5,.76),A('hb','H',1.35,-.5,-.76)],[B('ca','cb'),B('ca','o'),B('cb','o'),B('ca','ma'),B('ca','mb'),B('cb','ha'),B('cb','hb')]);methyl(h,'ma','ca',[-.76,-.68,.95]);methyl(h,'mb','ca',[-.76,-.68,-.95]);return h}
let e=epoxide(),e1=edit(e,h=>{removeBond(h,'cb','o');move(h,'o',[-.95,1.35,0]);charge(h,'o','−');attach(h,A('nu','O',1.15,-1.18,0),'cb');attach(h,A('ec','C',2.55,-1.18,0),'nu');attach(h,A('ec2','C',3.25,.12,0),'ec');attach(h,A('eh1','H',2.85,-1.8,.8),'ec');attach(h,A('eh2','H',2.85,-1.8,-.8),'ec');methyl(h,'ec2','ec',[.7,1.3,0]);move(h,'ha',[1.3,.58,.8]);move(h,'hb',[1.3,.58,-.8])}),e2=edit(e1,h=>{charge(h,'o','');attach(h,A('proton','H',-1.8,1.7),'o')});
mission(12,'Basic epoxide opening','Chapter 12 · slides 20–21, PDF pp.22–23','2,2-dimethyloxirane',e,[step('EtO⁻','EtOH · basic','Opened alkoxide','Ethoxide attacks the less hindered CH₂ carbon from the opposite side; its bond to the original epoxide oxygen breaks.',e1),step('EtOH','EtOH · basic','1-ethoxy-2-methylpropan-2-ol','Solvent transfers a proton to the alkoxide, regenerating ethoxide.',e2)],['EtO⁻','EtOH','CH₃OH','H₃O⁺']);
let f=epoxide(),f1=edit(f,h=>{attach(h,A('proton','H',0,2.15),'o');charge(h,'o','+')}),f2=edit(f1,h=>{removeBond(h,'ca','o');move(h,'o',[.95,1.35,0]);move(h,'proton',[1.5,2.05,0]);charge(h,'o','');attach(h,A('nu','O',-1.1,-1.35,0,'+'),'ca');attach(h,A('mc','C',-2.5,-1.6,0),'nu');methyl(h,'mc','nu',[-1,-.2,0]);attach(h,A('nh','H',-.6,-2.1,0),'nu');move(h,'ma',[-1.5,.45,.95]);move(h,'mb',[-1.5,.45,-.95]);for(let i=0;i<3;i++){atom(h,'mah'+i).p[1]+=1.13;atom(h,'mbh'+i).p[1]+=1.13}}),f3=edit(f2,h=>{detach(h,'nh');charge(h,'nu','')});
mission(12,'Acidic epoxide opening','Chapter 12 · slides 23–25, PDF pp.25–27','2,2-dimethyloxirane',f,[step('H⁺ (acid transfer)','MeOH · trace H₂SO₄','Protonated epoxide','The epoxide oxygen is protonated by the acidic solvent.',f1),step('CH₃OH','MeOH · trace H₂SO₄','Protonated ether alcohol','Methanol attacks the tertiary carbon of this protonated epoxide. Its C–O bond opens; backside displacement is favored.',f2),step('CH₃OH','MeOH · trace H₂SO₄','2-methoxy-2-methylpropan-1-ol','A solvent molecule removes the proton from the incoming methanol oxygen. Acid is regenerated.',f3)],['H⁺ (acid transfer)','CH₃OH','EtO⁻','Br₂']);
let t=G([A('c1','C',-.6,0),A('c2','C',.6,0),A('ht','H',1.66,0),A('m','C',-2.05,0)],[B('c1','c2',3),B('c2','ht'),B('c1','m')]);methyl(t,'m','c1',[-1,0,0]);let t1=edit(t,h=>{detach(h,'ht');charge(h,'c2','−')}),t2=edit(t1,h=>{charge(h,'c2','');attach(h,A('m2','C',2.05,0),'c2');methyl(h,'m2','c2',[1,0,0])});
// Source depicts butyl acetylide + methyl bromide; extend the model to the exact butyl chain.
function butylize(h){let p=atom(h,'m').p;for(let i=0;i<3;i++)detach(h,'mh'+i);let prev='m';for(let i=1;i<=3;i++){let id='b'+i;attach(h,A(id,'C',p[0]-i*1.15,i%2?.9:0,.1*i),prev);prev=id}for(let i=0;i<3;i++){let id=i===0?'m':'b'+i;let p=atom(h,id).p;attach(h,A(id+'ha','H',p[0],p[1]-.55,p[2]+.87),id);attach(h,A(id+'hb','H',p[0],p[1]+.55,p[2]-.87),id)}methyl(h,'b3','b2',[-1,.7,0]);return h}
mission(10,'Acetylide chain extension','Chapter 10 Part 2 · slides 9–10, PDF pp.12,14','1-hexyne',butylize(t),[step('NaNH₂','Liquid NH₃','Sodium hex-1-yn-1-ide','Amide removes the terminal alkyne proton. The acetylide is a carbon nucleophile.',butylize(t1)),step('CH₃Br','Acetylide alkylation conditions','2-heptyne','The acetylide attacks methyl bromide by SN2, making a new C–C bond; Br⁻ leaves.',butylize(t2))],['NaNH₂','CH₃Br','HBr','H₂O']);

// Additional lecture-based models. All positions are schematic, in angstrom-like units.
R['Cl₂']=G([A('cl1','Cl',-1,0),A('cl2','Cl',1,0)],[B('cl1','cl2')]);
R['Cl•']=G([A('cl','Cl',0,0,0,'•')],[]);
R['Cl⁻']=G([A('cl','Cl',0,0,0,'−')],[]);
R['HCl']=G([A('h','H',-.65,0),A('cl','Cl',.65,0)],[B('h','cl')]);
R['NH₃']=G([A('n','N',0,0),A('h1','H',.95,0,.25),A('h2','H',-.48,.83,.25),A('h3','H',-.48,-.83,.25)],[B('n','h1'),B('n','h2'),B('n','h3')]);
R['e⁻']=G([A('e','e',0,0,0,'−')],[]);
R['H₂']=G([A('h1','H',-.37,0),A('h2','H',.37,0)],[B('h1','h2')]);
R[':CCl₂']=G([A('c','C',0,0,0,':'),A('cl1','Cl',1.47,1),A('cl2','Cl',-1.47,1)],[B('c','cl1'),B('c','cl2')]);
function hAt(g,id,parent,dx,dy,dz){const p=atom(g,parent).p;attach(g,A(id,'H',p[0]+dx,p[1]+dy,p[2]+dz),parent)}
function tbutyl(X){let q=G([A('c','C',0,0),A('m1','C',-.51,1.44,0),A('m2','C',-.51,-.72,1.25),A('m3','C',-.51,-.72,-1.25),A('lg',X,1.6,0)],[B('c','m1'),B('c','m2'),B('c','m3'),B('c','lg')]);for(const id of ['m1','m2','m3'])methyl(q,id,'c',atom(q,id).p);return q}
// E2: choose the explicitly anti beta hydrogen on an ethyl-side projection.
let e2s=tbutyl('Br');move(e2s,'lg',[1.94,0,0]);move(e2s,'m1',[0,1.54,0]);for(const id of ['m1h0','m1h1','m1h2']){detach(e2s,id)}hAt(e2s,'m1h0','m1',-1.08,.35,0);hAt(e2s,'m1h1','m1',.51,.35,.88);hAt(e2s,'m1h2','m1',.51,.35,-.88);
let e2p=edit(e2s,h=>{detach(h,'m1h0');removeBond(h,'c','lg');charge(h,'lg','−');move(h,'lg',[3,0,0]);bondOrder(h,'c','m1',2);move(h,'m1',[0,1.34,0]);move(h,'m1h1',[.92,1.91,0]);move(h,'m1h2',[-.92,1.91,0]);for(const [id,x] of [['m2',1.31],['m3',-1.31]]){const p=atom(h,id).p;const np=[x,-.76,0];const diff=np.map((v,j)=>v-p[j]);move(h,id,np);for(let k=0;k<3;k++){const a=atom(h,id+'h'+k);a.p=a.p.map((v,j)=>v+diff[j])}}});
mission(9,'Concerted beta elimination','Chapter 9 · slide 4, PDF p.6','tert-butyl bromide',e2s,[step('EtO⁻','EtOH · strong base','2-methylpropene + Br⁻','Ethoxide abstracts the anti beta H while the C–Br bond breaks and C=C forms in the same step. Ethanol is omitted from the product view. Anti-periplanar describes the reacting H and Br, not alkene stereochemistry.',e2p)],['EtO⁻','I⁻','HBr','H₂O']);
// Radical halogenation: methane example on slide 24. Propagation only.
let mc=G([A('c','C',0,0),A('h1','H',.63,.63,.63),A('h2','H',.63,-.63,-.63),A('h3','H',-.63,.63,-.63),A('h4','H',-.63,-.63,.63)],[1,2,3,4].map(i=>B('c','h'+i)));
let mc1=edit(mc,h=>{detach(h,'h1');charge(h,'c','•');move(h,'h2',[1.08,0,0]);move(h,'h3',[-.54,.94,0]);move(h,'h4',[-.54,-.94,0])});
let mc2=edit(mc,h=>{detach(h,'h1');attach(h,A('cl','Cl',1.02,1.02,1.02),'c')});
mission(10,'Radical chlorination','Chapter 10 Part 1 · slide 24, PDF p.24; chain propagation concept','Methane',mc,[step('Cl•','Light / radical halogenation','Methyl radical','Cl• abstracts H to form HCl (omitted). The carbon radical has three bonds and an unpaired electron.',mc1),step('Cl₂','Light / radical halogenation','Chloromethane','The methyl radical takes a Cl atom from Cl₂. Cl• is regenerated. Further chlorination is possible; this mission stops at the first substitution.',mc2)],['Cl•','Cl₂','HCl','Br₂']);
// 4-octyne: retain all eight carbon identities across the electron/proton sequence.
function octyne(){let q=G([A('c3','C',-.6,0),A('c4','C',.6,0),A('c2','C',-2.06,0),A('c1','C',-2.85,1.28),A('c0','C',-4.3,1.28),A('c5','C',2.06,0),A('c6','C',2.85,-1.28),A('c7','C',4.3,-1.28)],[B('c3','c4',3),B('c3','c2'),B('c2','c1'),B('c1','c0'),B('c4','c5'),B('c5','c6'),B('c6','c7')]);for(const id of ['c2','c1','c5','c6']){hAt(q,id+'h0',id,0,.35,.98);hAt(q,id+'h1',id,0,-.35,-.98)}methyl(q,'c0','c1',[-1,0,0]);methyl(q,'c7','c6',[1,0,0]);return q}
let oct=octyne();let oct1=edit(oct,h=>{bondOrder(h,'c3','c4',2);charge(h,'c3','•');charge(h,'c4','−');for(const [ids,d] of [[['c0','c1','c2'],1],[['c5','c6','c7'],-1]])for(const id of ids){for(const a of h.atoms.filter(x=>x.id===id||x.id.startsWith(id+'h')))a.p[1]+=d*1.1}});
let oct2=edit(oct1,h=>{charge(h,'c4','');attach(h,A('h4','H',1.14,.94,0),'c4')});
let oct3=edit(oct2,h=>charge(h,'c3','−'));
let oct4=edit(oct3,h=>{charge(h,'c3','');attach(h,A('h3','H',-1.14,-.94,0),'c3')});
mission(10,'Dissolving-metal reduction','Chapter 10 Part 1 · slides 14–17, PDF pp.14–17','4-octyne',oct,[step('e⁻','Na / liquid NH₃','Radical anion','A solvated electron is transferred to the alkyne. One resonance depiction is shown.',oct1),step('NH₃','Na / liquid NH₃','Vinylic radical','The anionic site abstracts a proton from ammonia; trans radical geometry is favored.',oct2),step('e⁻','Na / liquid NH₃','Vinylic anion','A second solvated electron converts the radical to an anion.',oct3),step('NH₃','Na / liquid NH₃','(E)-4-octene','Proton transfer gives the trans alkene. Net anti addition is the result, not a concerted anti mechanism.',oct4)],['e⁻','NH₃','H₂','HBr']);
// Alcohol SN1: exact tert-butanol/HCl example.
let tb=tbutyl('O');move(tb,'lg',[1.43,0,0]);hAt(tb,'oh','lg',.48,.82,0);
let tb1=edit(tb,h=>{charge(h,'lg','+');hAt(h,'hp','lg',.48,-.82,0)});
let tb2=edit(tb1,h=>{removeBond(h,'c','lg');for(const id of ['lg','oh','hp'])atom(h,id).p[0]+=2;charge(h,'lg','');charge(h,'c','+');for(const [id,p] of [['m1',[0,1.52,0]],['m2',[0,-.76,1.32]],['m3',[0,-.76,-1.32]]]){let old=atom(h,id).p,delta=p.map((x,j)=>x-old[j]);move(h,id,p);for(let j=0;j<3;j++){let a=atom(h,id+'h'+j);a.p=a.p.map((x,k)=>x+delta[k])}}});
let tb3=edit(tb2,h=>{charge(h,'c','');attach(h,A('cl','Cl',1.78,0,0),'c');for(const id of ['m1','m2','m3']){for(const a of h.atoms.filter(a=>a.id===id||a.id.startsWith(id+'h')))a.p[0]-=.51}});
mission(11,'Tertiary alcohol substitution','Chapter 11 · slides 21–22, PDF pp.23–24','tert-butyl alcohol',tb,[step('HCl','Aqueous HCl','Protonated alcohol','Protonation turns OH into water, a better leaving group.',tb1),step('Ionization','Aqueous HCl','Tertiary carbocation + water','The C–O bond breaks heterolytically; the carbon becomes trigonal planar. This is the slow step.',tb2),step('Cl⁻','Aqueous HCl','tert-Butyl chloride + water','Chloride attacks the carbocation. This substrate has no stereocenter.',tb3)],['HCl','Ionization','Cl⁻','EtO⁻']);
// Ionization is an action, not a molecular reagent; it gets an explicit label instead of a fake molecule.
R.Ionization=null;
// Source slide 24: hydride rearrangement, 2-methylpentan-3-ol.
let hs=G([A('c2','C',-.77,0),A('c3','C',.77,0),A('m1','C',-1.55,1.25,.3),A('m2','C',-1.55,-1.25,.3),A('hshift','H',-.77,0,-1.08),A('c4','C',1.53,1.25,.2),A('c5','C',3,1.25,.2),A('o','O',1.34,-1.2,.1),A('h3','H',.77,0,-1.08)],[B('c2','c3'),B('c2','m1'),B('c2','m2'),B('c2','hshift'),B('c3','c4'),B('c4','c5'),B('c3','o'),B('c3','h3')]);for(const id of ['m1','m2','c5'])methyl(hs,id,'c2',[id==='c5'?1:-1,id==='m1'?1:id==='m2'?-1:0,0]);hAt(hs,'oh','o',.75,-.55,0);hAt(hs,'c4ha','c4',0,.55,.85);hAt(hs,'c4hb','c4',0,.55,-.85);
let hs1=edit(hs,h=>{charge(h,'o','+');hAt(h,'hp','o',-.55,-.75,0)}),hs2=edit(hs1,h=>{removeBond(h,'c3','o');for(const id of ['o','oh','hp'])atom(h,id).p[1]-=2;charge(h,'o','');charge(h,'c3','+');move(h,'h3',[1.2,-1,0])}),hs3=edit(hs2,h=>{removeBond(h,'c2','hshift');add(h,'c3','hshift');move(h,'hshift',[.9,-.4,-1]);charge(h,'c3','');charge(h,'c2','+')});let hs4=edit(hs3,h=>{charge(h,'c2','');attach(h,A('br','Br',-.7,0,-1.9),'c2')});
R['Hydride shift']=null;R['Br⁻']=G([A('br','Br',0,0,0,'−')],[]);
mission(11,'Carbocation rearrangement','Chapter 11 · slide 24, PDF p.26, Q11.12','2-methylpentan-3-ol',hs,[step('HBr','Strong acidic HBr','Protonated alcohol','Protonation activates OH.',hs1),step('Ionization','Strong acidic HBr','Secondary carbocation at C3','Water leaves; the secondary cation can rearrange.',hs2),step('Hydride shift','Strong acidic HBr','Tertiary carbocation at C2','The C2–H bond migrates with its electron pair to C3; the positive charge moves to C2. Carbon connectivity is unchanged.',hs3),step('Br⁻','Strong acidic HBr','2-bromo-2-methylpentane','Bromide traps the tertiary carbocation. No stereocenter remains at C2 because its methyl groups are identical.',hs4)],['HBr','Ionization','Hydride shift','Br⁻']);
// cis/trans-2-butene + dichlorocarbene (lecture slide 14), same-face bridge.
function butene(cis){let q=G([A('a','C',-.67,0),A('b','C',.67,0),A('ma','C',-1.42,1.3),A('mb','C',1.42,cis?1.3:-1.3),A('ha','H',-1.2,-.94),A('hb','H',1.2,cis?-.94:.94)],[B('a','b',2),B('a','ma'),B('a','ha'),B('b','mb'),B('b','hb')]);methyl(q,'ma','a',[-.75,1.3,0]);methyl(q,'mb','b',[.75,cis?1.3:-1.3,0]);return q}
function cyclo(q,cis){return edit(q,h=>{bondOrder(h,'a','b',1);attach(h,A('bridge','C',0,-1.2,0),'a');add(h,'bridge','b');h.atoms.push(A('cl1','Cl',0,-2.15,1.4),A('cl2','Cl',0,-2.15,-1.4));add(h,'bridge','cl1');add(h,'bridge','cl2');for(const [id,p] of [['ma',[-1.4,.55,1.22]],['mb',[1.4,.55,cis?1.22:-1.22]]]){const prev=atom(h,id).p,delta=p.map((x,j)=>x-prev[j]);move(h,id,p);for(let j=0;j<3;j++){let a=atom(h,id+'h'+j);a.p=a.p.map((x,k)=>x+delta[k])}}move(h,'ha',[-1.12,.4,-.9]);move(h,'hb',[1.12,.4,cis?-.9:.9])})}
for(const cis of [true,false]){let q=butene(cis);mission(10,(cis?'Cis':'Trans')+' alkene cyclopropanation','Chapter 10 Part 2 · slide 14, PDF p.18',(cis?'cis':'trans')+'-2-butene',q,[step(':CCl₂','Carbene addition conditions',(cis?'meso cis':'trans (one of racemic pair)')+'-1,1-dichloro-2,3-dimethylcyclopropane','Concerted syn cyclopropanation retains the starting alkene substituent relationship. '+(cis?'The identical methyl groups on the same face give a meso product.':'Opposite-face methyl groups give a racemic pair under achiral conditions; one member is displayed.'),cyclo(q,cis))],[':CCl₂','Br₂','H₂','HBr'])}


/* Lecture-based extension, original schematic models. */
const reg=(name,atoms,bonds)=>R[name]=G(atoms,bonds);
const pair=(name,a,b,d=1.5)=>reg(name,[A('ra',a,-d/2,0),A('rb',b,d/2,0)],[B('ra','rb')]);
pair('D₂O fragment','O','H');delete R['D₂O fragment'];
R['Mg']=null; // metallic reagent: no discrete molecular structure
R['PCC']=null; // ionic reagent; no invented single molecule
R['Cr(VI) oxidant']=null;
R['H₃PO₄']=G([A('p','P',0,0),A('o0','O',0,1.5),A('o1','O',1.4,-.55,.6),A('o2','O',-1.4,-.55,.6),A('o3','O',0,-.55,-1.4),A('h1','H',2.12,-.8,.7),A('h2','H',-2.12,-.8,.7),A('h3','H',0,-.8,-2.25)],[B('p','o0',2),B('p','o1'),B('p','o2'),B('p','o3'),B('o1','h1'),B('o2','h2'),B('o3','h3')]);
R['H₂PO₄⁻']=edit(R['H₃PO₄'],h=>{detach(h,'h3');charge(h,'o3','−')});
R['CH₃I']=edit(R['CH₃Br'],h=>{atom(h,'rbr').e='I';move(h,'rbr',[2.1,0,0])});
R['tBuO⁻']=tbutyl('O');charge(R['tBuO⁻'],'lg','−');move(R['tBuO⁻'],'lg',[1.43,0,0]);
R['mCPBA']=null; // represented by reagent label until validated full conformer
R['OsO₄ / NMMO']=null; // reagent system, not one molecule
R['Lindlar / H₂']=R['H₂'];
R['Ethylene oxide']=G([A('a','C',-.74,0),A('b','C',.74,0),A('o','O',0,1.22)],[B('a','b'),B('a','o'),B('b','o')]);for(const [id,d] of [['a',-1],['b',1]]){hAt(R['Ethylene oxide'],id+'h1',id,d*.5,-.6,.76);hAt(R['Ethylene oxide'],id+'h2',id,d*.5,-.6,-.76)}
function ring(n,double=false){const q=G([],[]),rad=1.53/(2*Math.sin(Math.PI/n));for(let j=0;j<n;j++){let th=2*Math.PI*j/n;q.atoms.push(A('r'+j,'C',rad*Math.cos(th),rad*Math.sin(th),0));q.bonds.push(B('r'+j,'r'+((j+1)%n),double&&j===0?2:1))}for(let j=0;j<n;j++){let th=2*Math.PI*j/n;const flat=double&&(j===0||j===1);hAt(q,'r'+j+'ha','r'+j,Math.cos(th)*(flat?1.08:.55),Math.sin(th)*(flat?1.08:.55),flat?0:.9);if(!flat)hAt(q,'r'+j+'hb','r'+j,Math.cos(th)*.55,Math.sin(th)*.55,-.9)}return q}
function cyclohexanol(){let q=ring(6);detach(q,'r0ha');hAt(q,'o','r0',0,0,1.43);atom(q,'o').e='O';hAt(q,'oh','o',.82,0,.45);return q}
let dh=cyclohexanol(),dh1=edit(dh,h=>{charge(h,'o','+');hAt(h,'hp','o',-.82,0,.45)}),dh2=edit(dh1,h=>{detach(h,'oh');detach(h,'hp');detach(h,'o');charge(h,'r0','+');const p=atom(h,'r0').p;move(h,'r0hb',[p[0]+1.08,p[1],0])}),dh3=edit(dh2,h=>{detach(h,'r1ha');charge(h,'r0','');bondOrder(h,'r0','r1',2);let p=atom(h,'r1').p;move(h,'r1hb',[p[0]+.54,p[1]+.94,0])});
mission(11,'Alcohol dehydration','Chapter 11 · slides 12–15, PDF pp.14–17','Cyclohexanol',dh,[step('H₃PO₄','Concentrated acid / heat','Protonated alcohol','OH is protonated, forming a good leaving group.',dh1),step('Ionization','Concentrated acid / heat','Cyclohexyl carbocation','Water leaves; the carbon is trigonal planar. Water is omitted from this view.',dh2),step('H₂PO₄⁻','Concentrated acid / heat','Cyclohexene','A conjugate base removes a beta H and the double bond forms, regenerating acid.',dh3)],['H₃PO₄','Ionization','H₂PO₄⁻','PCC']);
function chain(n){let q=G([],[]);for(let j=0;j<n;j++){q.atoms.push(A('c'+j,'C',j*1.25,(j%2)*.85,0));if(j)q.bonds.push(B('c'+(j-1),'c'+j));}for(let j=0;j<n;j++){let end=j===0||j===n-1;if(end)methyl(q,'c'+j,'', [j===0?-1:1,0,0]);else{hAt(q,'c'+j+'ha','c'+j,0,0,1.08);hAt(q,'c'+j+'hb','c'+j,0,0,-1.08)}}return q}
function alcohol(n,pos){let q=chain(n);let id='c'+pos;detach(q,id+(pos===0||pos===n-1?'h0':'ha'));attach(q,A('o','O',...atom(q,id).p.map((x,j)=>x+(j===2?1.43:0))),id);hAt(q,'oh','o',.8,0,.5);return q}
function carbonyl(q,pos){return edit(q,h=>{let id='c'+pos;detach(h,'oh');detach(h,id+(pos===0?'h1':'hb'));bondOrder(h,id,'o',2);let p=atom(h,id).p;move(h,'o',[p[0],p[1]-1.23,0]);if(pos===0)move(h,id+'h2',[p[0]-.94,p[1]+.54,0]);})}
let ox=alcohol(10,0);mission(11,'Primary alcohol to aldehyde','Chapter 11 · slide 45, PCC example','1-Decanol',ox,[step('PCC','Dry CH₂Cl₂','Decanal','Anhydrous PCC oxidizes the primary alcohol to an aldehyde; no aqueous hydrate is required or favored. Chromium byproducts are omitted.',carbonyl(ox,0))],['PCC','Cr(VI) oxidant','NaNH₂','H₂O']);
let ox2=alcohol(8,1);mission(11,'Secondary alcohol to ketone','Chapter 11 · 11.7, 2-octanol example','2-Octanol',ox2,[step('Cr(VI) oxidant','Aqueous oxidation conditions','2-Octanone','Chromate ester formation is followed by removal of the alpha H and C=O formation. This model shows the net transformation, not a discrete concerted single-step oxidation.',carbonyl(ox2,1))],['Cr(VI) oxidant','H₂O','NaNH₂','HBr']);
// Grignard formation and quench: exact bromoethane and ethylmagnesium bromide.
let eg=chain(2);detach(eg,'c1h0');hAt(eg,'br','c1',1.94,0,0);atom(eg,'br').e='Br';
let eg1=edit(eg,h=>{removeBond(h,'c1','br');let p=atom(h,'c1').p;attach(h,A('mg','Mg',p[0]+2.15,p[1],0),'c1');move(h,'br',[p[0]+4.55,p[1],0]);add(h,'mg','br')});
let eg2=edit(eg1,h=>{detach(h,'mg');detach(h,'br');hAt(h,'hp','c1',1.08,0,0)});
mission(10,'Grignard formation and protonolysis','Chapter 10 Part 2 · slides 2–7, PDF pp.4–10','Bromoethane',eg,[step('Mg','Dry ether / moisture-free','Ethylmagnesium bromide','The net insertion of Mg forms C–Mg and Mg–Br connectivity. Actual ether solvation/aggregation and surface mechanism are not modeled.',eg1),step('H₂O','Protic quench','Ethane','The strongly basic carbon abstracts a proton. Magnesium salts are omitted.',eg2)],['Mg','H₂O','CH₃I','PCC']);
let wt=tbutyl('O');move(wt,'lg',[1.43,0,0]);hAt(wt,'oh','lg',.8,.5,0);let wt1=edit(wt,h=>{detach(h,'oh');charge(h,'lg','−')});let wt2=edit(wt1,h=>{charge(h,'lg','');attach(h,A('mc','C',2.6,.82,0),'lg');methyl(h,'mc','lg',[1,.7,0])});
mission(12,'Williamson ether synthesis','Chapter 12 · slides 3–4, PDF pp.5–6','tert-Butyl alcohol',wt,[step('H⁻ (NaH)','Dry THF','tert-Butoxide','Deprotonate the alcohol. H₂ is omitted from this view.',wt1),step('CH₃Br','Dry SN2 conditions','Methyl tert-butyl ether','Alkoxide attacks methyl bromide, not a tertiary halide. The methyl C–O bond forms; bromide is omitted.',wt2)],['H⁻ (NaH)','CH₃Br','H₂O','HBr']);
// Exact lecture halohydrin connectivity, two mechanistic stages.
let hh=edit(epoxide(),h=>{removeBond(h,'cb','o');move(h,'o',[-1.0,1.45,0]);hAt(h,'oh','o',-.6,.75,0);attach(h,A('br','Br',1.95,-1.35,0),'cb');move(h,'ha',[1.28,.63,.8]);move(h,'hb',[1.28,.63,-.8])});let hh1=edit(hh,h=>{detach(h,'oh');charge(h,'o','−')});let hh2=edit(epoxide(),h=>{});
R['Ring closure']=null;
mission(12,'Halohydrin cyclization','Chapter 12 · slide 14, PDF p.16','1-Bromo-2-methylpropan-2-ol',hh,[step('OH⁻','Aqueous base','Halohydrin alkoxide','Hydroxide removes the OH proton; the alkoxide is the intramolecular nucleophile.',hh1),step('Ring closure','Aqueous base','2,2-Dimethyloxirane','Backside attack at CH₂ displaces bromide, producing the three-membered ring. Bromide is omitted.',hh2)],['OH⁻','Ring closure','HBr','H₂O']);
// 1-octene peracid epoxidation: source slide 11.
function terminalAlkene(n){let q=chain(n);detach(q,'c0h0');detach(q,'c1ha');bondOrder(q,'c0','c1',2);let p=atom(q,'c0').p;move(q,'c0h1',[p[0]-.95,p[1]+.52,0]);move(q,'c0h2',[p[0]-.12,p[1]-1.07,0]);p=atom(q,'c1').p;move(q,'c1hb',[p[0]+.1,p[1]+1.08,0]);return q}
function epoxyNet(q,a,b){return edit(q,h=>{bondOrder(h,a,b,1);let p=atom(h,a).p,t=atom(h,b).p;attach(h,A('epO','O',(p[0]+t[0])/2,(p[1]+t[1])/2,1.22),a);add(h,'epO',b)})}
let oc=terminalAlkene(8),oc1=epoxyNet(oc,'c0','c1');
mission(12,'Peracid epoxidation','Chapter 12 · slides 11–12, PDF pp.13–14','1-Octene',oc,[step('mCPBA','Peracid epoxidation conditions','2-Hexyloxirane (one enantiomer)','Concerted oxygen transfer forms both C–O bonds on the same face. Achiral conditions give a racemic mixture; one member is shown. Peracid byproduct omitted.',oc1)],['mCPBA','HBr','H₂O','CH₃Br']);
// Syn vs anti: same cyclic alkene substrate for direct visual comparison, concept-guide example.
let cy=ring(6,true);
function diol(q,anti){return edit(q,h=>{bondOrder(h,'r0','r1',1);for(const [id,sign] of [['r0',1],['r1',anti?-1:1]]){let p=atom(h,id).p;attach(h,A(id+'o','O',p[0],p[1],sign*1.43),id);hAt(h,id+'oh',id+'o',.7,.35,sign*.5);let th=id==='r0'?0:Math.PI/3;move(h,id+'ha',[p[0]+.55*Math.cos(th),p[1]+.55*Math.sin(th),-sign*.9])}})}
mission(12,'Syn dihydroxylation','Chapter 12 · 12.6 cyclohexene example','Cyclohexene',cy,[step('OsO₄ / NMMO','Catalytic oxidation / workup','cis-Cyclohexane-1,2-diol','Both C–O bonds form on the same face through a cyclic osmate ester. The model shows the net reaction; catalyst and workup byproducts omitted.',diol(cy,false))],['OsO₄ / NMMO','mCPBA','HBr','H₂O']);
let cyE=epoxyNet(cy,'r0','r1');for(const id of ['r0','r1']){let p=atom(cyE,id).p;let th=id==='r0'?0:Math.PI/3;move(cyE,id+'ha',[p[0]+.55*Math.cos(th),p[1]+.55*Math.sin(th),-.9])}
let cyEp=edit(cyE,h=>{charge(h,'epO','+');hAt(h,'hp','epO',0,0,.96)});
let cyOpen=edit(cyEp,h=>{removeBond(h,'epO','r1');charge(h,'epO','');let p=atom(h,'r0').p;move(h,'epO',[p[0],p[1],1.43]);move(h,'hp',[p[0]+.7,p[1]+.3,1.95]);let v=atom(h,'r1').p;attach(h,A('r1o','O',v[0],v[1],-1.43,'+'),'r1');hAt(h,'r1oh','r1o',.7,.35,-.5);hAt(h,'r1hp','r1o',-.7,.35,-.5);move(h,'r1ha',[v[0]+.27,v[1]+.48,.9])});
let cyDiol=edit(cyOpen,h=>{detach(h,'r1hp');charge(h,'r1o','')});
mission(12,'Anti dihydroxylation','Chapter 12 · 12.3, 12.5, 12.6 (concept comparison)','Cyclohexene',cy,[step('mCPBA','Peracid epoxidation conditions','Cyclohexene oxide','Concerted epoxidation puts the bridging oxygen on one face.',cyE),step('H⁺ (acid transfer)','Aqueous acid','Protonated epoxide','Protonation activates the ring.',cyEp),step('H₂O','Aqueous acid','Opened oxonium intermediate','Water attacks from the opposite face. The attacked C–O bond breaks and the new OH₂⁺ group is opposite the original oxygen.',cyOpen),step('H₂O','Aqueous acid','trans-Cyclohexane-1,2-diol (one enantiomer)','Solvent removes a proton; the two OH groups are trans. One member of the racemic pair is shown.',cyDiol)],['mCPBA','H⁺ (acid transfer)','H₂O','OsO₄ / NMMO']);
// Ring expansion: 1-cyclobutylethanol -> 1-methylcyclopentene.
let re=ring(4);detach(re,'r0ha');attach(re,A('x','C',2.5,0,0),'r0');attach(re,A('me','C',3.3,1.25,0),'x');methyl(re,'me','x',[.8,1.25,0]);hAt(re,'xh','x',.4,0,-1);attach(re,A('o','O',3.1,-1.25,0),'x');hAt(re,'oh','o',.7,-.6,0);
let re1=edit(re,h=>{charge(h,'o','+');hAt(h,'hp','o',-.6,-.7,0)}),re2=edit(re1,h=>{detach(h,'oh');detach(h,'hp');detach(h,'o');charge(h,'x','+')});
let re3=edit(re2,h=>{removeBond(h,'r0','r1');add(h,'x','r1');charge(h,'x','');charge(h,'r0','+');const ids=['r0','x','r1','r2','r3'];for(let j=0;j<5;j++){const id=ids[j],p=atom(h,id).p,th=j*2*Math.PI/5,np=[1.3*Math.cos(th),1.3*Math.sin(th),0],d=np.map((v,k)=>v-p[k]);move(h,id,np);for(const a of h.atoms.filter(a=>a.id!==id&&(a.id.startsWith(id+'h')||id==='x'&&(a.id==='me'||a.id.startsWith('meh')))))a.p=a.p.map((x,k)=>x+d[k])}});
let re4=edit(re3,h=>{removeBond(h,'x','xh');add(h,'r0','xh');charge(h,'r0','');charge(h,'x','+');let p=atom(h,'r0').p;move(h,'xh',[p[0]+.5,p[1],1])});
let re5=edit(re4,h=>{detach(h,'xh');charge(h,'x','');bondOrder(h,'r0','x',2);let p=atom(h,'r0').p;move(h,'r0hb',[p[0]+1.08,p[1],0])});
R['C–C migration']=null;
mission(11,'Ring expansion','Chapter 11 · slides 18–20, PDF pp.20–22','1-Cyclobutylethanol',re,[step('H₃PO₄','Acid / heat','Protonated alcohol','Acid protonates OH.',re1),step('Ionization','Acid / heat','Carbocation A','Water leaves, forming the exocyclic secondary carbocation.',re2),step('C–C migration','Acid / heat','Ring-expanded carbocation B','A ring C–C bond migrates to the adjacent carbocation, expanding the four-membered ring to five.',re3),step('Hydride shift','Acid / heat','Carbocation C','A hydride shift relocates the positive charge to the more substituted carbon.',re4),step('H₂PO₄⁻','Acid / heat','1-Methylcyclopentene','Beta deprotonation forms the major alkene. The lecture also shows a minor elimination branch.',re5)],['H₃PO₄','Ionization','C–C migration','Hydride shift','H₂PO₄⁻']);
// Integrated synthesis from lecture Ch10 Part2 slide 20. Net hydroboration/oxidation step.
let he=G([A('a','C',-.6,0),A('b','C',.6,0),A('ha','H',-1.66,0),A('hb','H',1.66,0)],[B('a','b',3),B('a','ha'),B('b','hb')]);let he1=edit(he,h=>{detach(h,'ha');charge(h,'a','−')});
let he2=edit(he1,h=>{charge(h,'a','');for(let j=0;j<5;j++){let id='p'+j;attach(h,A(id,'C',-2.06-j*1.25,(j%2)*.85,0),j?'p'+(j-1):'a');if(j===4)methyl(h,id,'',[-1,0,0]);else{hAt(h,id+'ha',id,0,.5,.95);hAt(h,id+'hb',id,0,.5,-.95)}}});
let he3=edit(he2,h=>{bondOrder(h,'a','b',1);attach(h,A('o','O',1.3,1.0,0),'b');bondOrder(h,'b','o',2);move(h,'hb',[1.4,-.7,0]);hAt(h,'ah1','a',0,.5,.95);hAt(h,'ah2','a',0,.5,-.95);move(h,'b',[.92,0,0])});
R['1-Bromopentane']=edit(chain(5),h=>{detach(h,'c0h0');hAt(h,'br','c0',-1.9,0,0);atom(h,'br').e='Br'});
R['1. Disiamylborane; 2. H₂O₂ / NaOH']=null;
mission(10,'Multistep synthesis of heptanal','Chapter 10 Part 2 · slides 17–20, PDF pp.21–24','Acetylene',he,[step('NaNH₂','Liquid NH₃','Sodium acetylide','Remove one terminal proton to form a carbon nucleophile.',he1),step('1-Bromopentane','Liquid NH₃','1-Heptyne','SN2 adds the five-carbon chain to acetylide; bromide is omitted.',he2),step('1. Disiamylborane; 2. H₂O₂ / NaOH','Hydroboration / oxidative workup','Heptanal','Anti-Markovnikov hydroboration–oxidation of a terminal alkyne gives an enol that tautomerizes to an aldehyde. Net transformation only.',he3)],['NaNH₂','1-Bromopentane','1. Disiamylborane; 2. H₂O₂ / NaOH','HBr']);


const conceptSections=[["c10s1"],["sec4"],["c11s1"],["c12s5"],["c12s5"],["c10s6"],["sec5"],["c10s4"],["c10s2"],["c11s3","sec6"],["c11s3","sec6"],["c10s7"],["c10s7"],["c11s2"],["c11s7"],["c11s7"],["c10s5"],["c12s2"],["c12s3","sec4"],["c12s3"],["c12s6"],["c12s3","c12s5","c12s6"],["c11s2"],["c10s6","c10s8"]];
function conceptLink(id){const m=id.match(/^c(10|11|12)s(\d+)$/),ch=m?'chapter'+m[1]:'research',label=m?m[1]+'.'+m[2]:'9.'+id.slice(3);return '<a class="concept-link" href="./#attraction/'+ch+'/'+id+'" target="_blank" rel="noopener">Concept '+label+' ↗</a>'}
function shiftGroup(g,ids,delta){for(const id of ids){let a=atom(g,id);a.p=a.p.map((v,k)=>v+delta[k])}}
function moveGroup(g,id,p){let old=atom(g,id).p;shiftGroup(g,g.atoms.filter(a=>a.id===id||a.id.startsWith(id+'h')).map(a=>a.id),p.map((v,k)=>v-old[k]))}
move(e2s,'lg',[1.94*Math.sqrt(8/9),-1.94/3,0]);
moveGroup(e2s,'m2',[-1.54*Math.sqrt(2/9),-1.54/3,1.54*Math.sqrt(2/3)]);
moveGroup(e2s,'m3',[-1.54*Math.sqrt(2/9),-1.54/3,-1.54*Math.sqrt(2/3)]);
move(e2s,'m1h0',[-1.09*Math.sqrt(8/9),1.54+1.09/3,0]);
move(e2s,'m1h1',[1.09*Math.sqrt(2/9),1.54+1.09/3,1.09*Math.sqrt(2/3)]);
move(e2s,'m1h2',[1.09*Math.sqrt(2/9),1.54+1.09/3,-1.09*Math.sqrt(2/3)]);
move(s1,'ns',[-1.82,0,0]);move(s1,'ec',[-2.48,-1.64,0]);moveGroup(s1,'ec2',[-3.98,-1.65,0]);move(s1,'eha',[-2.18,-2.2,.87]);move(s1,'ehb',[-2.18,-2.2,-.87]);
for(const q of [oct1,oct2,oct3,oct4]){
move(q,'c3',[-.67,0,0]);move(q,'c4',[.67,0,0]);
for(const [anchor,ids,np] of [['c2',['c0','c1','c2'],[-1.43,1.316,0]],['c5',['c5','c6','c7'],[1.43,-1.316,0]]]){
let p=atom(q,anchor).p,d=np.map((v,k)=>v-p[k]);shiftGroup(q,q.atoms.filter(a=>ids.some(id=>a.id===id||a.id.startsWith(id+'h'))).map(a=>a.id),d)}
if(atom(q,'h3'))move(q,'h3',[-1.215,-.944,0]);if(atom(q,'h4'))move(q,'h4',[1.215,.944,0]);
}
const vsub=(a,b)=>a.map((v,i)=>v-b[i]),vdot=(a,b)=>a.reduce((n,v,i)=>n+v*b[i],0),vcross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function torsion(g,ids){const p=ids.map(id=>atom(g,id).p);const u=vsub(p[1],p[0]),v=vsub(p[2],p[1]),w=vsub(p[3],p[2]),n=vcross(u,v),m=vcross(v,w);return Math.acos(Math.max(-1,Math.min(1,vdot(n,m)/(Math.hypot(...n)*Math.hypot(...m)))))*180/Math.PI}
function hand(g,ids){const p=ids.map(id=>atom(g,id).p);return vdot(vsub(p[0],p[3]),vcross(vsub(p[1],p[3]),vsub(p[2],p[3])))}
const stereoAudit={E2:torsion(e2s,['lg','c','m1','m1h0']),SN2:hand(s,['br','me','r','h'])*hand(s1,['ns','me','r','h'])<0,E:torsion(oct4,['c2','c3','c4','c5']),cisCyclopropane:atom(cases[11].steps[0].graph,'ma').p[2]*atom(cases[11].steps[0].graph,'mb').p[2]>0,transCyclopropane:atom(cases[12].steps[0].graph,'ma').p[2]*atom(cases[12].steps[0].graph,'mb').p[2]<0,syn:atom(cases[20].steps[0].graph,'r0o').p[2]*atom(cases[20].steps[0].graph,'r1o').p[2]>0,anti:atom(cases[21].steps.at(-1).graph,'epO').p[2]*atom(cases[21].steps.at(-1).graph,'r1o').p[2]<0};

const colors={C:'#68777f',H:'#e9e9e6',O:'#df6262',N:'#537fd7',Br:'#ad6b40',I:'#8d6bb5',S:'#d4b94e',Na:'#8f78c2',Cl:'#75b86b',e:'#a1dbef',Mg:'#6fba8a',P:'#e49b43'};
const radii={C:.34,H:.21,O:.32,N:.32,Br:.44,I:.48,S:.43,Na:.38,Cl:.42,e:.17,Mg:.42,P:.39};
function paint(canvas,g,rx,ry,zoom=1,preview=false){const rect=canvas.getBoundingClientRect();if(!rect.width||!rect.height)return;const d=Math.min(devicePixelRatio||1,2);canvas.width=Math.round(rect.width*d);canvas.height=Math.round(rect.height*d);const ctx=canvas.getContext('2d');ctx.scale(d,d);const w=rect.width,h=rect.height;let center=[0,0,0];g.atoms.forEach(a=>a.p.forEach((x,i)=>center[i]+=x/g.atoms.length));const extent=Math.max(1.5,...g.atoms.map(a=>Math.hypot(...a.p.map((x,i)=>x-center[i]))));const scale=Math.min(w,h)*.39/extent*zoom;const points={};for(const a of g.atoms){let [x,y,z]=a.p.map((v,i)=>v-center[i]);let X=x*Math.cos(ry)+z*Math.sin(ry),Z=-x*Math.sin(ry)+z*Math.cos(ry);let Y=y*Math.cos(rx)-Z*Math.sin(rx);Z=y*Math.sin(rx)+Z*Math.cos(rx);points[a.id]={x:w/2+X*scale,y:h/2-Y*scale,z:Z,a}}
const objects=[];for(const b of g.bonds){let p=points[b.a],q=points[b.b];if(!p||!q)continue;objects.push({z:(p.z+q.z)/2,draw(){let dx=q.x-p.x,dy=q.y-p.y,L=Math.hypot(dx,dy)||1;ctx.strokeStyle='#86939a';ctx.lineCap='round';ctx.lineWidth=Math.max(1.4,scale*.115);for(let j=0;j<b.n;j++){let o=(j-(b.n-1)/2)*scale*.15;ctx.beginPath();ctx.moveTo(p.x-dy/L*o,p.y+dx/L*o);ctx.lineTo(q.x-dy/L*o,q.y+dx/L*o);ctx.stroke()}}})}for(const p of Object.values(points)){objects.push({z:p.z,draw(){const a=p.a,r=Math.max(3,scale*(radii[a.e]||.35));const grad=ctx.createRadialGradient(p.x-r*.33,p.y-r*.36,r*.07,p.x,p.y,r);grad.addColorStop(0,'#fff');grad.addColorStop(.38,colors[a.e]||'#999');grad.addColorStop(1,a.e==='H'?'#9da5a7':'#30393c');ctx.fillStyle=grad;ctx.beginPath();ctx.arc(p.x,p.y,r,0,Math.PI*2);ctx.fill();if(!preview&&r>8){ctx.fillStyle=a.e==='H'?'#263238':'#fff';ctx.font='600 '+Math.max(9,r*.72)+'px system-ui';ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillText(a.e,p.x,p.y)}if(a.q){ctx.fillStyle=getComputedStyle(document.documentElement).getPropertyValue('--accent');ctx.font='bold '+Math.max(12,r*.9)+'px system-ui';ctx.textAlign='left';ctx.fillText(a.q,p.x+r,p.y-r)}}})}objects.sort((a,b)=>a.z-b.z).forEach(o=>o.draw())}


const originalModels={};
// The exact two-substitution exercise: 2-bromohexane -> 2-iodohexane -> methyl thioether.
const x0=clone(cases[1].graph);
for(const a of ['r5','r6','r5ha','r5hb','r6h0','r6h1','r6h2'])detach(x0,a);
detach(x0,'r4ha');detach(x0,'r4hb');methyl(x0,'r4','r3',[-1.3,-.2,.4]);
const flip=(g,ids)=>{for(const a of g.atoms)if(ids.includes(a.id))a.p[0]*=-1};
const unchanged=x0.atoms.filter(a=>a.id!=='br'&&a.id!=='c').map(a=>a.id);
const x1=edit(x0,g=>{detach(g,'br');flip(g,unchanged);attach(g,A('iod','I',-2.1,0,0),'c')});
const x2=edit(x1,g=>{detach(g,'iod');flip(g,unchanged);attach(g,A('sul','S',1.82,0,0),'c');attach(g,A('sm','C',2.55,-1.63,0),'sul');methyl(g,'sm','sul',[.73,-1.63,0])});
// Source PDF p.17 shows (S)-2-bromohexane (Br toward viewer, longer chain left); reflect all three stages to match S → R → S.
for(const graph of [x0,x1,x2])for(const a of graph.atoms)a.p[0]*=-1;
originalModels[0]=[x0,x1,x2];
R.NaI=R['I⁻'];R.NaCN=R['CN⁻'];R.NaH=R['H⁻ (NaH)'];R.NaOEt=R['EtO⁻'];R['NaSCH₃']=edit(R['CH₃O⁻'],g=>{atom(g,'ro').e='S';move(g,'ro',[.98,0,0])});
// Exact cyclic SN2 exercise: ethyl and bromine on opposite faces initially.
let cy9=ring(5);detach(cy9,'r0ha');let p9=atom(cy9,'r0').p;attach(cy9,A('br','Br',p9[0],p9[1],-1.94),'r0');move(cy9,'r0hb',[p9[0]+.55,p9[1],.9]);detach(cy9,'r2ha');p9=atom(cy9,'r2').p;attach(cy9,A('et','C',p9[0],p9[1],1.54),'r2');attach(cy9,A('et2','C',p9[0]-1.25,p9[1]+.6,2.13),'et');hAt(cy9,'eth1','et',.5,.8,.4);hAt(cy9,'eth2','et',.3,-.9,.4);methyl(cy9,'et2','et',[-1.25,.6,.59]);
const cy9p=edit(cy9,g=>{detach(g,'br');let p=atom(g,'r0').p;attach(g,A('cn','C',p[0],p[1],1.47),'r0');attach(g,A('nn','N',p[0],p[1],2.63),'cn');bondOrder(g,'cn','nn',3);move(g,'r0hb',[p[0]+.55,p[1],-.9])});originalModels[1]=[cy9,cy9p];
// Exact source-derived models for every other 3D studio mission are retained as additional playable missions.
return {cases,R,paint,clone,originalModels,conceptSections};

})();