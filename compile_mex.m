if( is_octave() ),
  mex -c nufft3df90.f dirft3d.f dfftpack.f next235.f
  mex nufft3d.c nufft3df90.o dirft3d.o dfftpack.o next235.o
else
  mex -c -compatibleArrayDims nufft3df90.f dirft3d.f dfftpack.f next235.f
  mex nufft3d.c nufft3df90.o dirft3d.o dfftpack.o next235.o
end