#include "ic3094.h"
#include "const.h"
#include "planets.h"
#include "ic3094_2.h"

catalog ic3094;

// Only called when this catalog is used, because working out so many stars takes a while
void initIC3094()
{
  if (ic3094.count() > 0)
  {
    return;
  }
  ic3094.setArg("I");
  star sol(		1.0,			1.00,			5780,		"G2V",		0,			0,	0,		0,		0,		mercury,	"Sol",		true,	"The Solar System");
  ic3094.addStar(sol);
  for (int i = 0; i < total_ic3094_stars; i++)
  {
    star temp(ic3094_stars[i]);
    ic3094.addStar(temp);
  }
}
