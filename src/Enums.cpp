#include "Enums.hpp"

border_position invert_direction(border_position direction){
    switch (direction) {
    case border_position::TOP:
        return border_position::BOTTOM;
    case border_position::BOTTOM:
        return border_position::TOP;
    case border_position::LEFT:
        return border_position::RIGHT;
    case border_position::RIGHT:
        return border_position::LEFT;
    }
    
}