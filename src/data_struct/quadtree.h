/* This file is part of FreeLB
 * 
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 * 
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of the GNU
 * General Public License as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 * 
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the
 * implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public
 * License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with FreeLB. If not, see
 * <https://www.gnu.org/licenses/>.
 * 
 */

// quadtree.h
#pragma once

#include <omp.h>

#include <cstdint>
#include <vector>

#include "data_struct/Vector.h"
#include "head.h"


// namespace tree {

// }  // namespace tree

template <typename T, unsigned int D>
class AbstractTree {
 protected:
  // vox
  std::array<Vector<T, D>*, D> voxels;
  // coarse grid id of uppper level
  std::size_t _id;

 public:
  template <typename... Args>
  AbstractTree(std::size_t id, Args... args) : _id(id), voxels{args...} {}
  std::size_t getId() const { return _id; }
  Vector<T, D>& getVoxel(int i) { return *voxels[i]; }
  const Vector<T, D>& getVoxel(int i) const { return *voxels[i]; }
  std::array<Vector<T, D>*, D>& getVoxels() { return voxels; }
  const std::array<Vector<T, D>*, D>& getVoxels() const { return voxels; }
};

template <typename T, unsigned int D>
class BasicTree : public Vector<T, D> {
 protected:
  // Vector<T, D> _center;
  T _radius;
  std::size_t _id;
  // voexl flag
  std::uint8_t _flag;

 public:
  BasicTree(const Vector<T, D>& center, T radius, std::size_t id, std::uint8_t flag)
      : Vector<T, D>(center), _radius(radius), _id(id), _flag(flag) {}
  Vector<T, D>& getCenter() { return *this; }
  const Vector<T, D>& getCenter() const { return *this; }
  T getRadius() const { return _radius; }
  std::size_t getId() const { return _id; }
  std::uint8_t getFlag() const { return _flag; }
  void setFlag(std::uint8_t flag) { _flag = flag; }
};

// quadtree without neighbors
template <typename T>
class QuadTree : public BasicTree<T, 2> {
 protected:
  bool _isLeaf;
  // refinement level: 1, 2, ...
  std::uint8_t _level;

  // parent and children nodes
  QuadTree<T>* _parent;
  /*
          2 | 3
          0 | 1
  */
  QuadTree<T>** _child;

 public:
  QuadTree(std::size_t id, const Vector<T, 2>& center, std::uint8_t level, std::uint8_t maxlevel,
           std::uint8_t flag, QuadTree<T>* parent = nullptr, T voxsize = T(1))
      : BasicTree<T, 2>(center, std::pow(T(0.5), level + 1) * voxsize, id, flag), _level(level),
        _parent(parent) {
    if (_level < maxlevel) {
      _isLeaf = false;
      _child = new QuadTree<T>*[4];
      Vector<T, 2> tmpCenter = this->getCenter();
      T halfradius = this->_radius * T(0.5);
      tmpCenter[0] = this->getCenter()[0] - halfradius;
      tmpCenter[1] = this->getCenter()[1] - halfradius;
      _child[0] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, this, voxsize);
      tmpCenter[0] = this->getCenter()[0] + halfradius;
      tmpCenter[1] = this->getCenter()[1] - halfradius;
      _child[1] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, this, voxsize);
      tmpCenter[0] = this->getCenter()[0] - halfradius;
      tmpCenter[1] = this->getCenter()[1] + halfradius;
      _child[2] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, this, voxsize);
      tmpCenter[0] = this->getCenter()[0] + halfradius;
      tmpCenter[1] = this->getCenter()[1] + halfradius;
      _child[3] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, this, voxsize);
    } else {
      _isLeaf = true;
    }
  }
  QuadTree(std::size_t id, const Vector<T, 2>& center, std::uint8_t level, std::uint8_t maxlevel,
           std::uint8_t flag, T rad, QuadTree<T>* parent)
      : BasicTree<T, 2>(center, rad, id, flag), _level(level), _parent(parent) {
    if (_level < maxlevel) {
      _isLeaf = false;
      _child = new QuadTree<T>*[4];
      Vector<T, 2> tmpCenter = this->getCenter();
      T halfradius = this->_radius * T(0.5);
      tmpCenter[0] = this->getCenter()[0] - halfradius;
      tmpCenter[1] = this->getCenter()[1] - halfradius;
      _child[0] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, halfradius, this);
      tmpCenter[0] = this->getCenter()[0] + halfradius;
      tmpCenter[1] = this->getCenter()[1] - halfradius;
      _child[1] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, halfradius, this);
      tmpCenter[0] = this->getCenter()[0] - halfradius;
      tmpCenter[1] = this->getCenter()[1] + halfradius;
      _child[2] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, halfradius, this);
      tmpCenter[0] = this->getCenter()[0] + halfradius;
      tmpCenter[1] = this->getCenter()[1] + halfradius;
      _child[3] = new QuadTree<T>(id, tmpCenter, _level + 1, maxlevel, flag, halfradius, this);
    } else {
      _isLeaf = true;
    }
  }
  QuadTree<T>* getParent() { return _parent; }
  QuadTree<T>** getChildren() { return _child; }
  QuadTree<T>* getChild(int i) { return _child[i]; }

  inline bool isInside(const Vector<T, 2>& pt) {
    return (std::abs(this->getCenter()[0] - pt[0]) < this->_radius &&
            std::abs(this->getCenter()[1] - pt[1]) < this->_radius);
  }
  void getLeafs(std::vector<BasicTree<T, 2>*>& leafs) {
    if (_isLeaf) {
      leafs.push_back(this);
    } else {
      _child[0]->getLeafs(leafs);
      _child[1]->getLeafs(leafs);
      _child[2]->getLeafs(leafs);
      _child[3]->getLeafs(leafs);
    }
  }
  void Refine() {
    _isLeaf = false;
    _child = new QuadTree<T>*[4];
    Vector<T, 2> tmpCenter = this->getCenter();
    T halfradius = this->_radius * T(0.5);
    tmpCenter[0] = this->getCenter()[0] - halfradius;
    tmpCenter[1] = this->getCenter()[1] - halfradius;
    _child[0] = new QuadTree<T>(this->getId(), tmpCenter, _level + 1, _level + 1, this->_flag,
                                halfradius, this);
    tmpCenter[0] = this->getCenter()[0] + halfradius;
    tmpCenter[1] = this->getCenter()[1] - halfradius;
    _child[1] = new QuadTree<T>(this->getId(), tmpCenter, _level + 1, _level + 1, this->_flag,
                                halfradius, this);
    tmpCenter[0] = this->getCenter()[0] - halfradius;
    tmpCenter[1] = this->getCenter()[1] + halfradius;
    _child[2] = new QuadTree<T>(this->getId(), tmpCenter, _level + 1, _level + 1, this->_flag,
                                halfradius, this);
    tmpCenter[0] = this->getCenter()[0] + halfradius;
    tmpCenter[1] = this->getCenter()[1] + halfradius;
    _child[3] = new QuadTree<T>(this->getId(), tmpCenter, _level + 1, _level + 1, this->_flag,
                                halfradius, this);
  }

  // lambda functions
  template <typename Func>
  void forEachLeaf(const Func& func) {
    if (_isLeaf) {
      func(this);
    } else {
      _child[0]->forEachLeaf(func);
      _child[1]->forEachLeaf(func);
      _child[2]->forEachLeaf(func);
      _child[3]->forEachLeaf(func);
    }
  }

  BasicTree<T, 2>* getAbstractTree() { return this; }
  std::uint8_t getLevel() const { return _level; }
};
