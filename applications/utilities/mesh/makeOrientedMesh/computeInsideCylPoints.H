
                scalar aa = (1.0 + ::sqr(dir));
                scalar bb = (-2.0*::sqr(dir)*p1x+2.0*(dir)*p1y);
                scalar cc = ::sqr(dir)*::sqr(p1x)+::sqr(p1y)-2*(dir)*p1x*p1y-::sqr(r0);

                scalar delta = ::sqr(bb)-4.0*aa*cc;
                scalar xpos = (-bb + ::sqrt(delta))/2.0/aa;
                scalar xneg = (-bb - ::sqrt(delta))/2.0/aa;

                scalar ypos = dir*(xpos - p1x) + p1y;
                scalar yneg = dir*(xneg - p1x) + p1y;

                //Info << "xpos = " << xpos << ", ypos = " << ypos << ", r0 = " << r0 << endl;
                //Info << "xneg = " << xneg << ", yneg = " << yneg << ", r0 = " << r0 << endl;

                scalar sinpos = ypos/r0;
                scalar cospos = xpos/r0;

                scalar sinneg = yneg/r0;
                scalar cosneg = xneg/r0;

                scalar costheta2 = p2x/::sqrt(sqr(p2x)+sqr(p2y));
                scalar sintheta2 = p2y/::sqrt(sqr(p2x)+sqr(p2y));

                //Info << "sinneg = " << sinneg << endl;
                //Info << "cosneg = " << cosneg << endl;
