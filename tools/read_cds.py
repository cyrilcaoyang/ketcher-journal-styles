"""Read the drawing settings stored in a ChemDraw style sheet (.cds/.cdx, binary CDX)."""
import struct,sys
FIX={0x0803:('chain angle','deg'),0x0805:('bond length','pt'),0x0806:('bold width','pt'),0x0807:('line width','pt'),0x0808:('margin width','pt'),0x0809:('hash spacing','pt')}
def read(path):
    b=open(path,'rb').read(); assert b[:8]==b'VjCD0100'; i=8+4+16+0; out={}
    # header is 28 bytes: magic(8) + reserved(4) + zeros(16); then tag/len records
    i=28
    while i+4<=len(b):
        tag,ln=struct.unpack_from('<HH',b,i)
        if tag==0 : i+=2; continue
        if tag&0x8000: i+=6; continue     # object: tag + 4-byte id
        i+=4; d=b[i:i+ln]; i+=ln
        if tag in FIX and ln==4: out[FIX[tag][0]]=(round(struct.unpack('<i',d)[0]/65536,3),FIX[tag][1])
        elif tag==0x0804 and ln==2: out['bond spacing']=(struct.unpack('<H',d)[0]/10,'% of length')
        elif tag in(0x080A,0x080B) and ln==8:
            f,face,size,col=struct.unpack('<4H',d); out['label' if tag==0x080A else 'caption']=(size/20,'pt','font',f,'face',hex(face))
        elif tag==0x0100: out['fonts raw']=d
    return out
for f in sys.argv[1:]:
    for k,v in read(f).items(): print(k,v)
