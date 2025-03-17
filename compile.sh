#
rm -rf wave && mkdir -p wave
#
# compile
#
qcc -grid=quadtree -events -autolink -O2 -Wall -pipe -D_FORTIFY_SOURCE=2 -disable-dimensions -o wave/wave wave.c -L$BASILISK/gl -lfb_tiny -lm
