#
mkdir -p wave
#
# compile
#
#CC99='mpicc -std=c99' qcc -grid=quadtree -events -autolink -O2 -Wall -pipe -D_FORTIFY_SOURCE=2 -D_MPI=1 -disable-dimensions -o wave/wave wave.c -L$BASILISK/gl -lfb_tiny -lm
qcc -grid=quadtree -events -autolink -O2 -Wall -pipe -D_FORTIFY_SOURCE=2 -disable-dimensions -o wave/wave wave.c -L$BASILISK/gl -lfb_tiny -lm
