import sys

with open('bubble.mp4.ppm', 'rb') as f:
    data = f.read()

# Unique marker: start of every frame
marker = b'P6 300 800 255\n'
frame = 0
pos = 0
while True:
    start = data.find(marker, pos)
    if start == -1:
        break
    # find next marker to get the end of this frame
    end = data.find(marker, start + len(marker))
    if end == -1:
        chunk = data[start:]
    else:
        chunk = data[start:end]
    with open(f'frames/frame-{frame:04d}.ppm', 'wb') as fout:
        fout.write(chunk)
    frame += 1
    if end == -1:
        break
    pos = end

print(f'Extracted {frame} frames.')
