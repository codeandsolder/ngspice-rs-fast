#!/usr/bin/env python3
"""Independent 504.12.1 four-port and circuit witnesses; accepts official OSDI."""
import pathlib
import subprocess
import sys
import tempfile

osdi = pathlib.Path(sys.argv[1]).resolve()
thermal_osdi = pathlib.Path(sys.argv[2]).resolve()
output = pathlib.Path(__file__).resolve().parent
pins = ('c', 'b', 'e', 's')
# Sign, ambient, MULT, AREA, M, buried layer resistors, signed intrinsic bias.
cases = [
    (1, 27, 1, 1, 1, 0, 0, 1.5, .76, 0, -.2),
    (-1, 75, 2, 1.5, 2, 2, 3, 1.2, .70, 0, -.15),
    (1, -40, 1.5, 2, 1, 2, 0, .35, .76, 0, -.2),
    (-1, 125, 1, .75, 2, 0, 3, .15, .55, 0, -.3),
]
opts = '.options abstol=1e-14 reltol=1e-8 vntol=1e-10 gmin=1e-13 method=gear'
with tempfile.TemporaryDirectory(prefix='mextram-oracle-') as d:
    scratch = pathlib.Path(d)
    def run(case, sources, commands, extra='', thermal=False):
        sign,temp,mult,area,m,outer,inner,*_ = case
        module = 'bjt504tva' if thermal else 'bjt504va'
        reference = thermal_osdi if thermal else osdi
        ports = 'c b e s dt' if thermal else 'c b e s'
        model = f'.model mx {module} type={sign} mult={mult*area*m} exmod=0 exphi=0 rcblx={outer} rcbli={inner} cbeo=25f cbco=31f dta=7 is=30a bf=200 kc=1 xibi=.25 ke=.7 ftaun=.4'
        deck = f'MEXTRAM independent solver witness\n.temp {temp}\n{opts}\n{sources}\nN1 {ports} mx\n{model}\n{extra}\n.control\npre_osdi {reference}\nset num_threads=1\nset wr_singlescale\nset numdgt=17\n{commands}\nquit\n.endc\n.end\n'
        (scratch/'case.cir').write_text(deck)
        proc = subprocess.run(['ngspice','-b','case.cir'],cwd=scratch,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if proc.returncode or 'Error' in proc.stdout:
            raise RuntimeError(proc.stdout+'\n'+deck)
        return proc.stdout
    def read(name):
        path=scratch/name
        rows=[[float(v) for v in line.split()] for line in path.read_text().splitlines()]
        path.unlink()
        return rows
    def emit(f,values):
        print('\t'.join(format(v,'.17g') for v in values),file=f)
    currents=' '.join(f'i(v{pin})' for pin in pins)
    with (output/'ports.tsv').open('w') as f, (output/'transient.tsv').open('w') as t, (output/'noise.tsv').open('w') as n:
        print('sign temp mult area m rcblx rcbli vc vb ve vs column frequency ic ib ie is yc_re yc_im yb_re yb_im ye_re ye_im ys_re ys_im',file=f)
        print('case time ic ib ie is',file=t)
        print('case frequency amplitude',file=n)
        for index,case in enumerate(cases):
            sign,*_=case
            volts=[sign*v for v in case[7:]]
            for col in range(4):
                sources='\n'.join(f'v{pin} {pin} 0 {volts[i]:.17g} ac {int(i==col)}' for i,pin in enumerate(pins))
                run(case,sources,f'op\nwrdata op.dat {currents}\nac dec 1 1e3 1e9\nwrdata ac.dat {currents}')
                dc=read('op.dat')[0][1:]
                for row in read('ac.dat'):
                    assert len(dc)==4 and len(row)==9
                    emit(f,[*case[:7],*volts,col,row[0],*[-v for v in dc],*[-v for v in row[1:]]])
            finish=[volts[0]*.85, volts[1]+sign*.035, volts[2],volts[3]]
            sources='\n'.join(f'v{pin} {pin} 0 pwl(0 {a:.17g} 1n {b:.17g} 2n {b:.17g})' for pin,a,b in zip(pins,volts,finish))
            run(case,sources,f'tran 20p 1.1n 0 0.5p\nlinearize {currents}\nwrdata tran.dat {currents}')
            for row in read('tran.dat'):
                if 2e-11 <= row[0] <= .98e-9: emit(t,[index,row[0],*[-v for v in row[1:]]])
            sources='\n'.join(f'v{pin} {pin} 0 {volts[i]:.17g} ac {int(i==1)}' for i,pin in enumerate(pins))
            run(case,sources,'noise v(out) vb dec 1 1e3 1e9\nsetplot noise1\nwrdata noise.dat onoise_spectrum','Hout out 0 vc 1')
            for row in read('noise.dat'): emit(n,[index,*row])

    with (output/'thermal.tsv').open('w') as f, (output/'feedback.tsv').open('w') as g:
        print('case column frequency ic ib ie is it yc_re yc_im yb_re yb_im ye_re ye_im ys_re ys_im yt_re yt_im',file=f)
        print('case frequency vc dt ic ib ie is vc_re vc_im dt_re dt_im',file=g)
        for index,case in enumerate(cases):
            sign,*_=case
            volts=[sign*v for v in case[7:]]
            thermal_pins=(*pins,'dt')
            for col in range(5):
                sources='\n'.join(f'v{pin} {pin} 0 {value:.17g} ac {int(i==col)}' for i,(pin,value) in enumerate(zip(thermal_pins,[*volts,20.])))
                vectors=currents+' i(vdt)'
                run(case,sources,f'op\nwrdata op.dat {vectors}\nac lin 1 1e6 1e6\nwrdata ac.dat {vectors}',thermal=True)
                dc=read('op.dat')[0][1:]
                ac=read('ac.dat')[0]
                assert len(dc)==5 and len(ac)==11
                emit(f,[index,col,ac[0],*[-v for v in dc],*[-v for v in ac[1:]]])
            sources='\n'.join([f'vc rail 0 {volts[0]:.17g}',f'vb b 0 {volts[1]:.17g} ac 1',f've e 0 {volts[2]:.17g}',f'vs s 0 {volts[3]:.17g}','rl rail c 500','cl c e 10p'])
            run(case,sources,f'op\nwrdata op.dat v(c) v(dt) {currents}\nac lin 1 1e6 1e6\nwrdata ac.dat v(c) v(dt)',thermal=True)
            dc=read('op.dat')[0][1:]; ac=read('ac.dat')[0]
            assert len(dc)==6 and len(ac)==5
            emit(g,[index,ac[0],*dc[:2],*[-v for v in dc[2:]],*ac[1:]])
