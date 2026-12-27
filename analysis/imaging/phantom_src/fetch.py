"""Downloads the head phantom from the KomaMRI project (MIT) into this folder and checks it.   python analysis/imaging/phantom_src/fetch.py"""
import hashlib, os, sys, time, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__))
COMMIT = '8f515b1b851b10e37a9d3a58a32f43901278a666'
PLACES = ['https://raw.githubusercontent.com/JuliaHealth/KomaMRI.jl/' + COMMIT + '/KomaMRIBase/src/datatypes/phantom/',
          'https://cdn.jsdelivr.net/gh/JuliaHealth/KomaMRI.jl@' + COMMIT + '/KomaMRIBase/src/datatypes/phantom/']
FILES = {'brain2D.mat': 'df2ecf32d1b73aa9efc6d58d312f01ce8c277b6b2b00ada4fc8ddbb5dc2f37e9',
         'brain3D.mat': '033f54c16d70523bb5e82f27c2b599854f1af61df464fb7495d725dc826557ac'}
def get(name, want):
    for turn in range(3):                                  # a busy server answers 503: try the next place, then wait and start over
        for place in PLACES:
            try:
                with urllib.request.urlopen(place + name, timeout=60) as r: data = r.read()
            except OSError as e: print(' ', place.split('/')[2], e); continue
            if hashlib.sha256(data).hexdigest() == want: return data
            print(' ', place.split('/')[2], 'sent a file with another checksum')
        time.sleep(5)
    sys.exit(name + ': could not be fetched. Nothing was written.')
for name, want in FILES.items():
    path = os.path.join(HERE, name)
    if not os.path.exists(path):
        print('fetching', name); data = get(name, want)
        with open(path, 'wb') as f: f.write(data)
    if hashlib.sha256(open(path, 'rb').read()).hexdigest() != want: sys.exit(name + ' is not the file we used: its checksum differs')
    print(name, 'ok')
