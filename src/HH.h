#pragma once

void HHall(int starttime, bool calibinit, double scaleA, int nthrds, DataOLG& dataOLG);
void HHfinalize(int starttime, int nthrds, DataOLG& dataOLG);
void HH(int sage0, int z0, int maxiter, double stol, double atol, DataOLG& dataOLG);
double HH_root(double lambdain, int sage0, int z0, DataOLG& dataOLG);
