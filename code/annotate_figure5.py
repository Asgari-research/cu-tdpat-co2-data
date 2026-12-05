"""Replace numerical labels and mechanistic wording on the supplied Figure 5 artwork.
Coordinates are relative to an 1173 x 1312 reference view. Structural graphics are unchanged.
Original artwork preserved; replacements describe the CIF, not a new structural render.
"""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import argparse
ROOT=Path(__file__).resolve().parents[1]
def run(out):
 src=(ROOT/'data/figure_05/artwork_base.jpg');im=Image.open(src).convert('RGB');d=ImageDraw.Draw(im);sx=im.width/1173;sy=im.height/1312
 def rect(xy):return tuple(round(v*(sx if i%2==0 else sy)) for i,v in enumerate(xy))
 def blank(xy):d.rectangle(rect(xy),fill='white')
 def text(x,y,s,size=17,fill='black',bold=False):
  font=ImageFont.truetype('/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf' if bold else '/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf',round(size*sx)) if Path('/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf').exists() else ImageFont.truetype('DejaVuSans.ttf',round(size*sx))
  d.text((round(x*sx),round(y*sy)),s,font=font,fill=fill,spacing=round(2*sy))
 # numeric text only; retain original arrows and models
 blank((1049,47,1144,112));text(1052,47,'Cu–O',21,'#1841c8');text(1049,72,'2.178(9) Å',16,'#1841c8');text(1050,91,'Occ. 1.0',15,'#1841c8')
 blank((607,348,854,413));text(612,351,'Occ. C (CO₂) = 0.333(3)',16);text(612,372,'Occ. O (CO₂) = 0.333(3)',16,'#b90000');text(612,393,'Occ. O (H₂O) = 0.667(3)',16,'#007d91')
 blank((871,365,1033,414));text(878,366,'Cu–O (H₂O)',20,'#007d91');text(878,390,'2.251(9) Å',17,'#007d91')
 blank((36,540,147,596));text(40,542,'O···H–N',20,'#007d91');text(40,570,'2.258 Å',18,'#007d91')
 blank((427,705,549,768));text(430,708,'O···H–N',22,'#b90000');text(431,738,'2.203 Å',18,'#b90000')
 blank((34,810,565,850));text(40,812,'O fractions: CO₂ 0.467(11); H₂O 0.517(18).',16);text(40,832,'Both guest models contact the same N–H motif.',16)
 blank((1017,615,1144,784));text(1021,617,'CO₂ band near\n2335 cm⁻¹ at\nlow total air\npressure.',15);text(1021,707,'No resolved\nsecondary\nbands here.',15)
 blank((40,886,554,910));text(43,885,'(e) DRIFTS: CO₂ dosing after humid-air conditioning',18,bold=True)
 blank((36,1225,565,1285));text(43,1227,'Humid air: 80% RH, 0 °C, 2 h; evacuation; spectra at 150 K.',15);text(43,1248,'The band near 2335 cm⁻¹ persists after water conditioning.',15);text(43,1269,'CO₂ adsorption following humid-air exposure.',15)
 # preserve measured curves; change only semantic interpretation in f.
 blank((874,966,1115,1017));text(930,973,'Water-assigned\naxial oxygen',16)
 blank((964,1025,1115,1075));text(984,1030,'Mixed guest\nconfigurations',16)
 blank((972,1086,1115,1131));text(985,1089,'CO₂ / water\nlinker contacts',16)
 blank((955,1143,1115,1186));text(971,1145,'Water-assigned\naxial oxygen',15)
 blank((634,1223,1118,1273));text(654,1226,'Paired Cu sites respond differently to water;',18,'#1841c8');text(660,1250,'CO₂ remains detectable at DMS2 and linker sites.',17,'#1841c8')
 out.parent.mkdir(parents=True,exist_ok=True);im.save(out)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
