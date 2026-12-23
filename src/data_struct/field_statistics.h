/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// field_statistics.h

#pragma once

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <utility>
#include <vector>

#include "data_struct/field_struct.h"
#include "data_struct/owned_cells.h"

template <typename BLOCKFIELDMANAGER>
class FieldStatistics {
private:
	const BLOCKFIELDMANAGER& BFM;

	// useolap=true: owned cells only; false: all cells.
	template <typename BlockFieldT, typename Func>
	static std::size_t forEachCell(const BlockFieldT& blockfield, std::size_t fieldSize,
	                               bool useolap, Func&& func) {
		if (!useolap) {
			for (std::size_t id = 0; id < fieldSize; ++id) {
				func(id);
			}
			return fieldSize;
		}

		std::size_t size{};
		flbgeo::forEachOwnedCell<flbgeo::CellPhase::Owned>(
			blockfield.getBlock(), [&](std::size_t id) {
				func(id);
				++size;
			});
		return size;
	}

	// Shared implementation of the flag/value histogram printers.
	template <bool FlagMode>
	void printStatistics(std::size_t fieldidx, bool printpercentage, bool useolap) const {
		std::size_t TotalCount{};
		std::size_t Total{};
		std::vector<std::pair<FieldDataType, std::size_t>> count;
		std::vector<std::pair<FieldDataType, std::size_t>> Result;
		mpi().barrier();

		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			TotalCount += forEachCell(blockfield, field.size(), useolap, [fieldView, &count](std::size_t id) {
				const auto var = fieldView[id];
				auto it = std::find_if(count.begin(), count.end(), [var](const auto& p) {
					if constexpr (FlagMode) {
						return util::isFlag(var, p.first);
					} else {
						return var == p.first;
					}
				});
				if (it != count.end()) {
					++it->second;
				} else {
					count.push_back({var, std::size_t{1}});
				}
			});
		}

#ifdef MPI_ENABLED
		// merge all ranks' vector
		mpi().reduce(TotalCount, Total, MPI_SUM);
		// 1. prepare send buffers
		std::vector<FieldDataType> sendbuf;
		std::vector<std::size_t> countsendbuf;
		for (const auto& p : count) {
			sendbuf.push_back(p.first);
			countsendbuf.push_back(p.second);
		}
		// 2. determine the size of send buffers
		int sendbuf_size = static_cast<int>(sendbuf.size());
		// 3. gather the sizes at the main rank
		std::vector<int> recvcounts(mpi().getSize());
		MPI_Gather(&sendbuf_size, 1, MPI_INT, recvcounts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
		// 4. allocate space for receiving all sendbuf at the main rank
		std::vector<int> displs(mpi().getSize(), 0);
		int total_size{};
		IF_MPI_RANK(0) {
			for (int i = 0; i < mpi().getSize(); ++i) {
				displs[i] = total_size;
				total_size += recvcounts[i];
			}
		}
		std::vector<FieldDataType> recvbuf(total_size);
		std::vector<std::size_t> countrecvbuf(total_size);
		// 5. gather all sendbuf at the main rank
		mpi().gatherv(sendbuf.data(), sendbuf_size, recvbuf.data(), recvcounts.data(), displs.data());
		mpi().gatherv(countsendbuf.data(), sendbuf_size, countrecvbuf.data(), recvcounts.data(), displs.data());
		// 6. process at the main rank
		MPI_RANK(0);
		for (int i = 0; i < total_size; ++i) {
			const auto& var = recvbuf[i];
			auto it = std::find_if(Result.begin(), Result.end(), [var](const auto& p) {
				if constexpr (FlagMode) {
					return util::isFlag(var, p.first);
				} else {
					return var == p.first;
				}
			});
			if (it != Result.end()) {
				it->second += countrecvbuf[i];
			} else {
				Result.push_back({var, countrecvbuf[i]});
			}
		}
#else
		Result = count;
		Total = TotalCount;
#endif
		// sort the vector
		std::sort(Result.begin(), Result.end(), [](const auto& a, const auto& b) {
			return a.first < b.first;
		});
		// print info
		if constexpr (FlagMode) {
			std::cout << "[Flag statistics]:" << std::endl;
			std::cout << "  Flag | ";
		} else {
			std::cout << "[Value statistics]:" << std::endl;
			std::cout << "Value | ";
		}
		if (printpercentage) std::cout << "Percent% | ";
		std::cout << "Count" << std::endl;
		for (const auto& p : Result) {
			if constexpr (FlagMode) {
				std::cout << "  " << std::setw(7) << std::left << static_cast<int>(p.first);
			} else {
				std::cout << std::setw(8) << std::left << p.first;
			}
			if (printpercentage) {
				std::cout << std::setw(11) << std::left
				          << static_cast<FloatType>(p.second) / Total * 100;
			}
			std::cout << p.second << std::endl;
		}
	}

public:
	using FieldDataType = typename BLOCKFIELDMANAGER::datatype;
	using FloatType = typename BLOCKFIELDMANAGER::float_type;
	static constexpr unsigned int dim = BLOCKFIELDMANAGER::dim;

	FieldStatistics(const BLOCKFIELDMANAGER& bfm) : BFM(bfm) {}

	// get the average value of a field
	FieldDataType getAverage(std::size_t fieldidx = 0, bool useolap = true) const {
		FieldDataType TotalSum{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalSum)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			FieldDataType sum{};
			const std::size_t size = forEachCell(blockfield, field.size(), useolap, [fieldView, &sum](std::size_t id) {
				sum += fieldView[id];
			});
			if (size > 0) TotalSum += sum / size;
		}

		TotalSum /= BFM.size();
#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalSum, MPI_SUM);
		TotalSum /= mpi().getSize();
#endif
		return TotalSum;
	}

	// get the average value of a field
	template<typename FieldType, typename FlagType>
	FieldDataType getAverage(const BlockFieldManager<FieldType, FloatType, dim>& FlagFM, FlagType flag, std::size_t fieldidx = 0, bool useolap = true) const {
		FieldDataType TotalSum{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalSum)
#endif
		for (std::size_t iField = 0; iField < BFM.getBlockFields().size(); ++iField) {
			const auto& blockfield = BFM.getBlockField(iField);
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto& flagf = FlagFM.getBlockField(iField).getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			const auto flagView = flbgeo::detail::makeArrayView(flagf);

			FieldDataType sum{};
			std::size_t size{};
			forEachCell(blockfield, field.size(), useolap,
			            [fieldView, flagView, &flag, &sum, &size](std::size_t id) {
				if (util::isFlag(flagView[id], flag)) {
					sum += fieldView[id];
					++size;
				}
			});
			FieldDataType temp = size == 0 ? FieldDataType{} : sum/size;
			TotalSum += temp;
		}

		TotalSum /= BFM.size();
#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalSum, MPI_SUM);
		TotalSum /= mpi().getSize();
#endif
		return TotalSum;
	}

	// get the maximum value of a field
	FieldDataType getMax(std::size_t fieldidx = 0, bool useolap = true) const {
		FieldDataType TotalMax{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(max : TotalMax)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			FieldDataType max{};
			forEachCell(blockfield, field.size(), useolap, [fieldView, &max](std::size_t id) {
				max = max > fieldView[id] ? max : fieldView[id];
			});
			TotalMax = TotalMax > max ? TotalMax : max;
		}

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalMax, MPI_MAX);
#endif
		return TotalMax;
	}

	// get the minimum value of a field
	FieldDataType getMin(std::size_t fieldidx = 0, bool useolap = true) const {
		FieldDataType TotalMin{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(min : TotalMin)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			FieldDataType min{};
			forEachCell(blockfield, field.size(), useolap, [fieldView, &min](std::size_t id) {
				min = min < fieldView[id] ? min : fieldView[id];
			});
			TotalMin = TotalMin < min ? TotalMin : min;
		}

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalMin, MPI_MIN);
#endif
		return TotalMin;
	}

	// get number of a kind of value in a field
	std::size_t getCount(const FieldDataType value, std::size_t fieldidx = 0, bool useolap = true) const {
		std::size_t TotalValueCount{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalValueCount)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			std::size_t count{};
			forEachCell(blockfield, field.size(), useolap,
			            [fieldView, &value, &count](std::size_t id) {
				if (fieldView[id] == value) ++count;
			});
			TotalValueCount += count;
		}

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalValueCount, MPI_SUM);
#endif
		return TotalValueCount;
	}

	// get the percentage of a kind of value in a field
	FloatType getPercentage(const FieldDataType value, std::size_t fieldidx = 0, bool useolap = true) const {
		std::size_t TotalCount{};
		std::size_t TotalValueCount{};
		FloatType Result{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalCount, TotalValueCount)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			std::size_t count{};
			TotalCount += forEachCell(blockfield, field.size(), useolap,
			                          [fieldView, &value, &count](std::size_t id) {
				if (fieldView[id] == value) ++count;
			});
			TotalValueCount += count;
		}

		Result = static_cast<FloatType>(TotalValueCount) / TotalCount;

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(Result, MPI_SUM);
		Result /= mpi().getSize();
#endif
		return Result;
	}

	// get number of a kind of flag in a flag field
	std::size_t getFlagCount(const FieldDataType flag, std::size_t fieldidx = 0, bool useolap = true) const {
		std::size_t TotalValueCount{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalValueCount)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			std::size_t count{};
			forEachCell(blockfield, field.size(), useolap,
			            [fieldView, &flag, &count](std::size_t id) {
				if (util::isFlag(fieldView[id], flag)) ++count;
			});
			TotalValueCount += count;
		}

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(TotalValueCount, MPI_SUM);
#endif
		return TotalValueCount;
	}

	// get the percentage of a kind of flag value in a flag field
	FloatType getFlagPercentage(const FieldDataType flag, std::size_t fieldidx = 0, bool useolap = true) const {
		std::size_t TotalCount{};
		std::size_t TotalValueCount{};
		FloatType Result{};
		mpi().barrier();

#ifdef _OPENMP
#pragma omp parallel for num_threads(Thread_Num) schedule(static) reduction(+ : TotalCount, TotalValueCount)
#endif
		for (const auto& blockfield : BFM.getBlockFields()) {
			const auto& field = blockfield.getFieldType().getField(fieldidx);
			const auto fieldView = flbgeo::detail::makeArrayView(field);
			std::size_t count{};
			TotalCount += forEachCell(blockfield, field.size(), useolap,
			                          [fieldView, &flag, &count](std::size_t id) {
				if (util::isFlag(fieldView[id], flag)) ++count;
			});
			TotalValueCount += count;
		}

		Result = static_cast<FloatType>(TotalValueCount) / TotalCount;

#ifdef MPI_ENABLED
		mpi().reduceAndBcast(Result, MPI_SUM);
		Result /= mpi().getSize();
#endif
		return Result;
	}

	// print statistics of a flag field
	void printFlagStatistics(std::size_t fieldidx = 0, bool printpercentage = true, bool useolap = true) const {
		printStatistics<true>(fieldidx, printpercentage, useolap);
	}

	// print statistics of a field
	void printValueStatistics(std::size_t fieldidx = 0, bool printpercentage = true, bool useolap = true) const {
		printStatistics<false>(fieldidx, printpercentage, useolap);
	}
};
